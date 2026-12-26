#!/usr/bin/env python3
"""
16 independent negative/tamper tests for PC-006250 certified verification suite.
Every test mutates an isolated temporary copy (or calls the solver with a corrupted flag)
and asserts that verify_all rejects the corruption. Never modifies repository files.
"""

from __future__ import annotations

import json
import math
import pathlib
import shutil
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import verify_all as va


def copy_data(tmp: pathlib.Path, src_data: pathlib.Path) -> pathlib.Path:
    dst = tmp / "data"
    shutil.copytree(src_data, dst)
    return dst


def mutate_json(path: pathlib.Path, fn) -> None:
    obj = json.loads(path.read_text(encoding="utf-8"))
    fn(obj)
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def expect_reject(fn, label: str) -> bool:
    try:
        fn()
    except (AssertionError, ValueError, KeyError, RuntimeError):
        print(f"REJECTED {label}")
        return True
    print(f"ERROR_NOT_REJECTED {label}")
    return False


def main() -> int:
    root = pathlib.Path(__file__).resolve().parent.parent
    src_data = root / "data"
    rejected = 0
    tests = []

    def add(name: str, fn):
        tests.append((name, fn))

    def data_test(name: str, filename: str, mutator):
        def _run():
            with tempfile.TemporaryDirectory() as td:
                dd = copy_data(pathlib.Path(td), src_data)
                mutate_json(dd / filename, mutator)
                va.run_all(dd, None, write_outputs=False)
        add(name, _run)

    # 1-11: Verbatim data, cross-table, AIC, cutoff, matching, and errata tampering
    data_test("T01_bad_DD_feb_chi2", "cls_ensembles_2026.json",
              lambda d: d["subchannel_fits_2602_17204_and_seminar"]["DD_I1_2602_17204_X252_8levels"].update(chi2=5.85))
    data_test("T02_bad_sim_cross_block", "cls_ensembles_2026.json",
              lambda d: d["subchannel_fits_2602_17204_and_seminar"]["simultaneous_RUB_Nov26_62levels"].update(combined_chi2=65.14))
    data_test("T03_bad_hadspec_alpha_scan", "hadspec_2607_19009_tables.json",
              lambda d: d["table_alpha_scan"][0].update(reported_Lambda_alpha_GeV=0.500))
    data_test("T04_bad_aic_ordering_swap", "hadspec_2607_19009_tables.json",
              lambda d: d["table_pole_couplings_16_models"].__setitem__(
                  slice(0, 2), [d["table_pole_couplings_16_models"][1], d["table_pole_couplings_16_models"][0]]))
    data_test("T05_bad_cutoff_tail_exceeds_0p02", "hadspec_2607_19009_tables.json",
              lambda d: d["table_pole_couplings_16_models"][0].update(at2_pcut2=0.010))
    data_test("T06_bad_K0_vs_K0inv_tie", "hadspec_2607_19009_tables.json",
              lambda d: d["table_pole_couplings_16_models"][9].update(chi2=30.60))
    data_test("T07_bad_erratum_E4_mask", "hadspec_2607_19009_tables.json",
              lambda d: d["brh_reference_fit"].update(chi2_main_text_line234=27.88))
    data_test("T08_bad_erratum_E5_mask", "hadspec_2607_19009_tables.json",
              lambda d: d["reported_aic_averages"].update(Gamma_line317_MeV=55.0))
    data_test("T09_bad_erratum_E12_mask", "literature_tcc_poles.json",
              lambda d: d["poles"][0].update(dE_err_minus_abstract=-7.2))
    data_test("T10_bad_matching_c0_mD2", "literature_tcc_poles.json",
              lambda d: d["dawid_2505_05466_matching"].update(reported_c0_mD2=-10.0))
    data_test("T11_bad_matching_K0_0", "literature_tcc_poles.json",
              lambda d: d["dawid_2505_05466_matching"].update(reported_K0_0=150.0))

    # 12: Verbatim printed Eq.(725) must violate D-wave threshold scaling & shift det
    def t12():
        mD, mDs, mpi, g = 1886.0 / 5666.0, 2010.0 / 5666.0, 391.0 / 5666.0, 12.57
        v1 = abs(va.brh_E_pw_mat(1e-3, 1.3e-3, mD, mDs, mpi, g, swap_DDs=True, fix_DD=False)[1, 1])
        v2 = abs(va.brh_E_pw_mat(5e-4, 6.5e-4, mD, mDs, mpi, g, swap_DDs=True, fix_DD=False)[1, 1])
        slope = math.log(v1 / v2) / math.log(2.0)
        assert abs(slope - 4.0) < 0.05, f"Printed Eq.(725) slope={slope:.3f} != 4.0"
    add("T12_bad_OPE_Eq725_printed_DD", t12)

    # 13: Prose D/D* index swap must break SS kernel agreement
    def t13():
        mD, mDs, mpi, g = 1886.0 / 5666.0, 2010.0 / 5666.0, 391.0 / 5666.0, 12.57
        v_ok = va.brh_E_pw_mat(0.08, 0.13, mD, mDs, mpi, g, swap_DDs=True, fix_DD=True)[0, 0]
        v_bad = va.brh_E_pw_mat(0.08, 0.13, mD, mDs, mpi, g, swap_DDs=False, fix_DD=True)[0, 0]
        assert abs(v_bad - v_ok) / abs(v_ok) < 1e-6, "Prose D/D* swap shifted SS kernel"
    add("T13_bad_OPE_prose_DDs_swap", t13)

    # 14: Sign-flipped unitarity imaginary part must fail optical theorem Im(M) = M^dag rho M
    def t14():
        mD, mDs, mpi = 1886.0 / 5666.0, 2010.0 / 5666.0, 0.06906
        MI, _, rho = va.solve_brh_MI(complex(0.695, 0.0), mD, mDs, mpi, 12.57, 170.0,
                                     math.sqrt(0.03467), 24, 3.40, -41.0, 927.0,
                                     include_D=True, fix_DD=True, above_thr=True)
        MI_bad = MI.conj()  # flips sign of Im(M) -> violates optical theorem
        lhs = (MI_bad - MI_bad.conj().T) / (2j)
        rhs = MI_bad.conj().T @ (rho * np.eye(2)) @ MI_bad
        err = float(np.max(np.abs(lhs - rhs)) / np.max(np.abs(rhs)))
        assert err < 1e-4, f"Sign-flipped amplitude violated unitarity err={err:.3e}"
    add("T14_bad_unitarity_sign_flip", t14)

    # 15: Corrupted manifest SHA-256 must fail verify_manifest
    def t15():
        with tempfile.TemporaryDirectory() as td:
            tr = pathlib.Path(td)
            (tr / "a.txt").write_text("hello\n", encoding="utf-8")
            mf = {"files": {"a.txt": va.sha256_file(tr / "a.txt")}}
            (tr / "manifest.json").write_text(json.dumps(mf), encoding="utf-8")
            (tr / "a.txt").write_text("hello!\n", encoding="utf-8")
            va.verify_manifest(tr)
    add("T15_bad_manifest_sha256", t15)

    # 16: Missing manifest-tracked file must fail verify_manifest
    def t16():
        with tempfile.TemporaryDirectory() as td:
            tr = pathlib.Path(td)
            mf = {"files": {"missing.txt": "0" * 64}}
            (tr / "manifest.json").write_text(json.dumps(mf), encoding="utf-8")
            va.verify_manifest(tr)
    add("T16_bad_missing_manifest_file", t16)

    for name, fn in tests:
        if expect_reject(fn, name):
            rejected += 1
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")
    return 0 if rejected == len(tests) else 1


if __name__ == "__main__":
    sys.exit(main())
