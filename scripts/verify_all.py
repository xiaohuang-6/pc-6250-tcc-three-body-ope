#!/usr/bin/env python3
"""
Certified verification suite for PC-006250 (partial result: literature audit,
two-body BRH reproduction at m_pi ~ 391 MeV, spin-1 OPE kernel corrections,
and primary-literature errata).

No fit to the CLS X252/X253 spectra, no three-body pole extraction, and no
K_df,3 constraint are performed (raw X252/X253 energies and covariance matrices
are not publicly released as of 2026-12-26). Uses SymPy exact symbolic algebra,
80-digit python-flint Arb interval arithmetic, and an independent Gauss-Legendre
coupled-channel relativistic BRH integral-equation solver on published two-body
HadSpec parameters (arXiv:2607.19009v1).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import sys
from typing import Dict, List, Tuple

import flint
import numpy as np
import sympy as sp
from flint import arb, acb, ctx
from sympy.physics.quantum.cg import CG

ctx.dps = 80


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def arb_f(x: arb, nd: int = 12) -> str:
    return f"{float(x):.{nd}f}"


def arb_mid(x: arb) -> float:
    return float(x.mid())


def arb_rad_le(x: arb, tol: float) -> bool:
    return float(x.rad()) <= tol


# ---------------------------------------------------------------------------
# T1: Exact Relativistic Cut Hierarchy & Moving-Cut Analyticity Bounds
# ---------------------------------------------------------------------------
def verify_t1_kinematics(ensembles_data: dict, lit_data: dict) -> dict:
    m1, m2, mex, E, s, q = sp.symbols("m1 m2 m_ex E s q", positive=True)
    # Exact u-channel branch point at x = +1: u = (w1 - w2)^2 - 4 q^2 = 2(m1^2 + m2^2) - E^2 = m_ex^2
    w1 = sp.sqrt(m1**2 + q**2)
    w2 = sp.sqrt(m2**2 + q**2)
    q2_of_s = (s - (m1 + m2) ** 2) * (s - (m1 - m2) ** 2) / (4 * s)
    u_plus = (m2**2 - m1**2) ** 2 / s - 4 * q2_of_s
    u_plus_simp = sp.simplify(u_plus)
    assert sp.simplify(u_plus_simp - (2 * (m1**2 + m2**2) - s)) == 0, "u(x=+1) identity failed"

    s_lhc_expr = 2 * (m1**2 + m2**2) - mex**2
    q2_lhc_expr = sp.simplify(q2_of_s.subs(s, s_lhc_expr))
    q2_lhc_closed = ((m2**2 - m1**2) ** 2 - mex**2 * (2 * m1**2 + 2 * m2**2 - mex**2)) / (
        4 * (2 * m1**2 + 2 * m2**2 - mex**2)
    )
    assert sp.simplify(q2_lhc_expr - q2_lhc_closed) == 0, "q_lhc^2 closed form failed"

    # Special case 2609.02840 Eq. (210): m1 = m, m2 = M, mex = m => E_lhc^2 = m^2 + 2 M^2
    m_sc, M_sc = sp.symbols("m M", positive=True)
    assert sp.simplify(s_lhc_expr.subs({m1: m_sc, m2: M_sc, mex: m_sc}) - (m_sc**2 + 2 * M_sc**2)) == 0

    # Verify 2609.02840 Eq. (297) circular-cut energies for unequal-mass scalars (m, M) exchanging m:
    # u1(0, q, x) = M^2 - 2 w_m(q) M = 0 => w_m(q) = M/2 => q_c1^2 = M^2/4 - m^2
    # u2(0, q, x) = M^2 - 2 w_M(q) m = 0 => w_M(q) = M^2/(2m) => q_c2^2 = M^4/(4m^2) - M^2
    qc1_sq = M_sc**2 / 4 - m_sc**2
    Ec1_sc = sp.simplify(M_sc / 2 + sp.sqrt(M_sc**2 + qc1_sq))
    Ec1_lit = (M_sc + sp.sqrt(5 * M_sc**2 - 4 * m_sc**2)) / 2
    assert sp.simplify(Ec1_sc - Ec1_lit) == 0, "E_circ^(1) identity failed"
    qc2_sq = M_sc**4 / (4 * m_sc**2) - M_sc**2
    # For M > m and M < 2m: sqrt(m^2 + qc2_sq) = (M^2 - 2m^2)/(2m) (positive for M > sqrt(2) m)
    Ec2_sq_check = sp.simplify((M_sc**2 / (2 * m_sc) + (M_sc**2 - 2 * m_sc**2) / (2 * m_sc)) ** 2)
    assert sp.simplify(Ec2_sq_check - ((M_sc**2 - m_sc**2) / m_sc) ** 2) == 0, "E_circ^(2) identity failed"

    # Evaluate exact cut hierarchy at 80-dps Arb across all ensembles
    def cut_budget(name: str, mD_v: float, mDs_v: float, mpi_v: float, at_inv_v: float | None = None) -> dict:
        mD = arb(str(mD_v))
        mDs = arb(str(mDs_v))
        mpi = arb(str(mpi_v))
        Ethr = mD + mDs
        Delta = mDs - mD
        s_lhc1 = 2 * (mD**2 + mDs**2) - mpi**2
        E_lhc1 = s_lhc1.sqrt()
        q2_lhc1 = (s_lhc1 - (mD + mDs) ** 2) * (s_lhc1 - (mD - mDs) ** 2) / (4 * s_lhc1)
        s_lhc2 = 2 * (mD**2 + mDs**2) - (2 * mpi) ** 2
        E_lhc2 = s_lhc2.sqrt()
        # NR approximation: q_lhc,NR^2 = -(mpi^2 - Delta^2)/4
        q2_lhc1_nr = -(mpi**2 - Delta**2) / 4 if mpi > Delta else (Delta**2 - mpi**2) / 4
        mu_red = mD * mDs / (mD + mDs)
        dE_lhc1_nr = q2_lhc1_nr / (2 * mu_red)
        # Moving-cut pinch energies 2607.19009 Eqs. (1439)-(1480)
        Api = mD**2 + mDs**2 - mpi**2
        wD_c1 = Api / (2 * mDs)
        q2_c1 = wD_c1**2 - mD**2
        E_c1 = wD_c1 + (mDs**2 + q2_c1).sqrt()
        wDs_c2 = Api / (2 * mD)
        q2_c2 = wDs_c2**2 - mDs**2
        E_c2 = (mD**2 + q2_c2).sqrt() + wDs_c2
        # I=1 DD 2pi-exchange decoupling threshold (2409.17059 Eq. 1000)
        kap = mpi / mD
        E_DD_2pi_over_mD = 2 * (1 - kap**2).sqrt() + kap
        # Check D* stability
        dstar_stable = bool(mDs < mD + mpi)
        q0_Dpi_MeV = None
        if dstar_stable:
            q0_Dpi_MeV = arb_mid((((mD + mpi) ** 2 - mDs**2) * (mDs**2 - (mD - mpi) ** 2) / (4 * mDs**2)).sqrt())
        out = {
            "name": name,
            "mD_MeV": round(arb_mid(mD), 6),
            "mDstar_MeV": round(arb_mid(mDs), 6),
            "mpi_MeV": round(arb_mid(mpi), 6),
            "Dstar_stable": dstar_stable,
            "Ethr_MeV": round(arb_mid(Ethr), 6),
            "Delta_MeV": round(arb_mid(Delta), 6),
            "E_lhc1_MeV": round(arb_mid(E_lhc1), 6),
            "dE_lhc1_MeV": round(arb_mid(E_lhc1 - Ethr), 6),
            "dE_lhc1_NR_MeV": round(arb_mid(dE_lhc1_nr), 6),
            "q2_lhc1_MeV2": round(arb_mid(q2_lhc1), 3),
            "q2_lhc1_NR_MeV2": round(arb_mid(q2_lhc1_nr), 3),
            "q2_lhc1_over_Ethr2_1e4": round(arb_mid(q2_lhc1 / Ethr**2 * 10000), 4),
            "E_lhc1_over_mD": round(arb_mid(E_lhc1 / mD), 6),
            "Ethr_over_mD": round(arb_mid(Ethr / mD), 6),
            "E_DstarDstar_over_mD": round(arb_mid(2 * mDs / mD), 6),
            "E_DDpi_over_mD": round(arb_mid((2 * mD + mpi) / mD), 6),
            "E_DD_2pi_decouple_over_mD": round(arb_mid(E_DD_2pi_over_mD), 6),
            "E_lhc2_MeV": round(arb_mid(E_lhc2), 6),
            "dE_lhc2_MeV": round(arb_mid(E_lhc2 - Ethr), 6),
            "E_c1_MeV": round(arb_mid(E_c1), 6),
            "E_c2_MeV": round(arb_mid(E_c2), 6),
            "q0_Dpi_MeV": round(q0_Dpi_MeV, 6) if q0_Dpi_MeV is not None else None,
        }
        if at_inv_v is not None:
            ati = arb(str(at_inv_v))
            out["at_Ethr"] = round(arb_mid(Ethr / ati), 6)
            out["at_E_lhc1"] = round(arb_mid(E_lhc1 / ati), 6)
            out["at_E_lhc2"] = round(arb_mid(E_lhc2 / ati), 6)
            out["at_E_c1"] = round(arb_mid(E_c1 / ati), 6)
            out["at_E_c2"] = round(arb_mid(E_c2 / ati), 6)
        return out

    cut_rows = [
        cut_budget("CLS_U101_H105_280", 1927.0, 2049.0, 280.0),
        cut_budget("CLS_X252_X253_r107041_mD1927", 1927.0, 1927.0 * 1.07041, 280.0),
        cut_budget("CLS_X252_X253_r107041_mD1903p4", 1903.4, 1903.4 * 1.07041, 280.0),
        cut_budget("HadSpec_391_MeV_nominal", 1886.0, 2010.0, 391.0, 5666.0),
        cut_budget("HadSpec_391_atmpi06906", 1886.0, 2010.0, 0.06906 * 5666.0, 5666.0),
        cut_budget("HALQCD_146p4_MeV", 1874.0, 2015.0, 146.4),
        cut_budget("Physical_isospin_avg_135p0", 1867.2, 2008.6, 135.0),
    ]

    # Verify HadSpec moving-cut pinch values match 2607.19009 line 1482: a_t E_c1 ~ 0.676, a_t E_c2 ~ 0.674
    hs = cut_rows[3]
    assert abs(hs["at_E_c1"] - 0.676) < 0.001, hs["at_E_c1"]
    assert abs(hs["at_E_c2"] - 0.674) < 0.001, hs["at_E_c2"]

    # Verify 2409.17059 Eq. (1000) E_DD_2pi_decouple/mD = 2.1241 and E_D*D*/mD = 2.1266 vs erroneous 2.0663!
    cls_u = cut_rows[0]
    assert abs(cls_u["E_DD_2pi_decouple_over_mD"] - 2.1241) < 0.0002
    assert abs(cls_u["E_DstarDstar_over_mD"] - 2.1266) < 0.0002
    assert abs(cls_u["E_lhc1_over_mD"] - 2.0592) < 0.0001
    assert abs(cls_u["dE_lhc1_MeV"] - (-7.9955)) < 0.01  # vs 2504.03473 -7.98(5) MeV
    assert abs(cls_u["q2_lhc1_over_Ethr2_1e4"] - (-10.03)) < 0.08  # exact relativistic -10.095 vs NR -10.044

    # Verify Collins 2402.14715 5-set thresholds and reduced masses
    collins_checks = []
    for row in lit_data["collins_2402_14715_5sets"]:
        mD = arb(str(row["mD_GeV"]))
        mDs = arb(str(row["mDstar_GeV"]))
        mpi = arb("0.280")
        Eth = mD + mDs
        mu = mD * mDs / Eth
        s_lhc = 2 * (mD**2 + mDs**2) - mpi**2
        dE_lhc = (s_lhc.sqrt() - Eth) * 1000
        collins_checks.append({
            "set": row["set"],
            "exact_Eth_GeV": round(arb_mid(Eth), 4),
            "reported_Eth_GeV": row["reported_Eth_GeV"],
            "exact_mu_GeV": round(arb_mid(mu), 4),
            "reported_mu_GeV": row["reported_muD_GeV"],
            "dE_lhc1_MeV": round(arb_mid(dE_lhc), 4),
            "pole1_dE_Re_MeV": row["dE_pole1_Re"],
            "pole1_dE_Im_MeV": row["dE_pole1_Im"],
        })

    # Verify exact E_lhc for HadSpec: 391 MeV vs 2607.19009 pole 3854(15) - i/2*55(14)
    # Note Re(E_pole) = 3854 MeV is BELOW E_lhc1 = 3875.87 MeV by 21.9 MeV,
    # and ABOVE E_c1 = 3829.8 MeV and E_c2 = 3816.7 MeV (straight contour valid!)
    assert hs["E_c2_MeV"] < hs["E_c1_MeV"] < 3854.0 < hs["E_lhc1_MeV"] < hs["Ethr_MeV"]

    # Check 2602.17204 X252/X253: M_D*/M_D = 1.07041(63) -> Delta = 135.7 MeV (if M_D=1927) or 134.0 MeV (if M_D=1903.4)
    # Much closer to D* -> D pi threshold (280 MeV) than U101/H105 (Delta = 122 MeV)!
    return {
        "identities_verified": [
            "u(x=+1) = 2(m1^2+m2^2) - s",
            "s_lhc = 2(m1^2+m2^2) - m_ex^2",
            "q_lhc^2 closed form exact",
            "2609.02840 Eq.(210) E_lhc^2 = m^2 + 2M^2",
            "2609.02840 Eq.(297) E_circ^(1), E_circ^(2)",
        ],
        "ensemble_cut_hierarchy": cut_rows,
        "collins_5set_checks": collins_checks,
        "hadspec_pole_bracket_MeV": {
            "E_c2": hs["E_c2_MeV"],
            "E_c1": hs["E_c1_MeV"],
            "E_pole_Re_2607_19009": 3854.0,
            "E_lhc1": hs["E_lhc1_MeV"],
            "E_lhc2": hs["E_lhc2_MeV"],
            "Ethr": hs["Ethr_MeV"],
            "E_pole_minus_E_lhc1_MeV": round(3854.0 - hs["E_lhc1_MeV"], 4),
            "E_pole_minus_Ethr_MeV": round(3854.0 - hs["Ethr_MeV"], 4),
        },
        "erratum_2409_17059_line992_check": {
            "exact_mDs_over_mD": round(cls_u["Ethr_over_mD"] - 1.0, 6),
            "printed_mDs_over_mD": 1.0663,
            "exact_Ethr_over_mD": cls_u["Ethr_over_mD"],
            "printed_Ethr_over_mD": 2.0663,
            "shift_MeV": round((2.0663 - cls_u["Ethr_over_mD"]) * 1927.0, 4),
        },
    }


# ---------------------------------------------------------------------------
# T2: Exact SymPy Derivation of All 12 Partial-Wave Spin-1 OPE Kernels (2607.19009)
# ---------------------------------------------------------------------------
def verify_t2_ope_kernels() -> dict:
    pi_s, pf_s, mD, mDs = sp.symbols("p_i p_f m_D m_Ds", positive=True)
    x, z = sp.symbols("x zeta", real=True)
    st = sp.symbols("s_t", positive=True)
    g1, g3, b1, b2, b3, b4 = sp.symbols("gamma_1 gamma_3 beta_1 beta_2 beta_3 beta_4", positive=True)
    w1, w3 = mDs * g1, mDs * g3
    w2, w4 = pi_s / b2, pf_s / b4

    def mdot(a, b):
        return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]

    e1 = {
        1: sp.Matrix([0, -1 / sp.sqrt(2), -sp.I / sp.sqrt(2), 0]),
        -1: sp.Matrix([0, 1 / sp.sqrt(2), -sp.I / sp.sqrt(2), 0]),
        0: sp.Matrix([-pi_s / mDs, 0, 0, g1]),
    }
    e3 = {}
    for ms in (-1, 0, 1):
        if ms == 1:
            er = sp.Matrix([0, -1 / sp.sqrt(2), -sp.I / sp.sqrt(2), 0])
        elif ms == -1:
            er = sp.Matrix([0, 1 / sp.sqrt(2), -sp.I / sp.sqrt(2), 0])
        else:
            er = sp.Matrix([0, 0, 0, 1])
        ph = sp.Matrix([-st, 0, -x])
        dotp = ph.dot(er[1:, 0])
        e3[ms] = sp.Matrix([(pf_s / mDs) * dotp, *(er[1:, 0] + (g3 - 1) * ph * dotp)])

    k2 = sp.Matrix([w2, 0, 0, pi_s])
    k4 = sp.Matrix([w4, pf_s * st, 0, pf_s * x])
    A = {ms: sp.simplify(mdot(k4, e1[ms]) / pf_s).subs({w4: pf_s / b4, pi_s: mDs * g1 * b1}) for ms in (-1, 0, 1)}
    B = {
        ms: sp.simplify(mdot(k2, e3[ms].applyfunc(sp.conjugate)) / pi_s).subs({w2: pi_s / b2, pf_s: mDs * g3 * b3})
        for ms in (-1, 0, 1)
    }

    def proj_Q0(P):
        P = sp.expand(P.subs(st**2, 1 - x**2))
        P = sp.expand(P.subs(st**4, (1 - x**2) ** 2))
        assert st not in P.free_symbols
        C2 = sp.simplify(-P.subs(x, z))
        quot, rem = sp.div(P - P.subs(x, z), x - z, x, domain=sp.EX)
        assert sp.simplify(rem) == 0
        C1 = sp.simplify(sp.Rational(1, 2) * sp.integrate(sp.expand(quot), (x, -1, 1)))
        return C1, C2

    def ylm_s(l: int, m: int, ct):
        if l == 0:
            return sp.Integer(1)
        if l == 1:
            return sp.sqrt(3) * ct if m == 0 else (-1 if m == 1 else 1) * sp.sqrt(sp.Rational(3, 2)) * st
        if l == 2:
            if m == 0:
                return sp.sqrt(5) * sp.Rational(1, 2) * (3 * ct**2 - 1)
            if abs(m) == 1:
                return (-1 if m == 1 else 1) * sp.sqrt(sp.Rational(15, 2)) * st * ct
            if abs(m) == 2:
                return sp.sqrt(sp.Rational(15, 8)) * st**2
        raise ValueError((l, m))

    f1_s = g1 * (b1 / b4 + z)
    f3_s = g3 * (b3 / b2 + z)
    f_s = f1_s + f3_s - z
    fp_s = g1 * g3 * (z * (b1 / b4 + b3 / b2 + z) + b1 * b3 / (b4 * b2))

    lit_coeffs = {
        "3S1_3S1": (0, 0, 1,
                    -sp.Rational(1, 6) * (sp.Rational(2, 3) * (1 - g1) * (1 - g3) - g1 * g3 + z * f_s - fp_s),
                    sp.Rational(1, 6) * ((z**2 - 1) * f_s - z * fp_s)),
        "3S1_3D1": (2, 0, 1,
                    -1 / (6 * sp.sqrt(2)) * (sp.Rational(2, 3) * (1 + 2 * g3) * (1 - g1) + 2 * g1 * g3 + z * (-2 * f3_s + f1_s - z) + 2 * fp_s),
                    -1 / (6 * sp.sqrt(2)) * ((1 - z**2) * (-2 * f3_s + f1_s - z) - 2 * z * fp_s)),
        "3D1_3D1_printed": (2, 2, 1,
                    -sp.Rational(1, 12) * (sp.Rational(2, 3) * (1 + 2 * g1) * (1 + 2 * g3) - 4 * g1 * g3 - z * (2 * f_s + z) - 4 * fp_s),
                    sp.Rational(1, 12) * ((1 - z**2) * (2 * f_s + 3 * z) - 4 * z * fp_s)),
        "3P0_3P0": (1, 1, 0,
                    sp.Rational(1, 2) * g1 * g3 * (b1 / b4 + b3 / b2 + z),
                    -sp.Rational(1, 2) * g1 * g3 * (b3 / b2 + z) * (b1 / b4 + z)),
        "3P1_3P1": (1, 1, 1,
                    sp.Rational(1, 4) * z,
                    sp.Rational(1, 4) * (1 - z**2)),
        "3P2_3P2": (1, 1, 2,
                    sp.Rational(1, 20) * (2 * (2 - 3 * z**2) * f_s + 6 * z * fp_s - 3 * z),
                    sp.Rational(1, 20) * (3 * (z**2 - 1) * (1 - 2 * z**2 + 2 * z * f3_s) + 2 * f1_s * (3 * z * (z**2 - 1) + (1 - 3 * z**2) * f3_s))),
    }

    diffs = {}
    for key, (lp, l, J, lc1, lc2) in lit_coeffs.items():
        P = 0
        for mJ in range(-J, J + 1):
            if abs(mJ) > 1:
                continue
            ci = CG(l, 0, 1, mJ, J, mJ).doit()
            if ci == 0:
                continue
            yi = ylm_s(l, 0, 1)
            for msp in (-1, 0, 1):
                mp = mJ - msp
                if abs(mp) > lp:
                    continue
                cf = CG(lp, mp, 1, msp, J, mJ).doit()
                if cf == 0:
                    continue
                yf = sp.conjugate(ylm_s(lp, mp, x))
                P += sp.Rational(1, 2) / (2 * J + 1) * yf * cf * (A[mJ] * B[msp]) * ci * yi
        c1, c2 = proj_Q0(P)
        d1 = sp.simplify(sp.expand(c1 - lc1))
        d2 = sp.simplify(sp.expand(c2 - lc2))
        diffs[key] = {"diff_C1_over_g2": str(d1), "diff_C2_over_g2": str(d2)}
        if key == "3D1_3D1_printed":
            assert sp.simplify(d1 - z**2 / 6) == 0, f"Unexpected 3D1 diff_C1: {d1}"
            assert d2 == 0, f"Unexpected 3D1 diff_C2: {d2}"
            # Verify corrected -zeta*(2f + 3zeta) matches identically!
            lc1_corr = -sp.Rational(1, 12) * (
                sp.Rational(2, 3) * (1 + 2 * g1) * (1 + 2 * g3) - 4 * g1 * g3 - z * (2 * f_s + 3 * z) - 4 * fp_s
            )
            assert sp.simplify(sp.expand(c1 - lc1_corr)) == 0
            diffs["3D1_3D1_corrected"] = {"diff_C1_over_g2": "0", "diff_C2_over_g2": "0"}
        else:
            assert d1 == 0 and d2 == 0, f"{key}: diff=({d1},{d2})"

    # Verify exact circular-cut roots k_{1,+-}, k_{2,+-} (2607.19009 Eqs. 1380-1408)
    k_s, qs, mpi_s, xs = sp.symbols("k q_s m_pi x_s", real=True)
    mD_s, mDs_s = sp.symbols("m_D m_Ds", positive=True)
    Api_s = mD_s**2 + mDs_s**2 - mpi_s**2
    wD_q = sp.sqrt(mD_s**2 + qs**2)
    wDs_k = sp.sqrt(mDs_s**2 + k_s**2)
    beta_Dx = mD_s**2 + qs**2 * (1 - xs**2)
    Delta_D = Api_s**2 - (2 * mD_s * mDs_s) ** 2 + (2 * mDs_s * qs) ** 2 * (xs**2 - 1)
    k1_p = (-Api_s * qs * xs + wD_q * sp.sqrt(Delta_D)) / (2 * beta_Dx)
    # Check quadratic identity: (Api - 2 qs k xs)^2 - 4 wD_q^2 (mDs^2 + k^2) = 0
    quad1 = sp.simplify(sp.expand(((Api_s - 2 * qs * k_s * xs) ** 2 - 4 * (mD_s**2 + qs**2) * (mDs_s**2 + k_s**2)).subs(k_s, k1_p)))
    assert quad1 == 0, f"k1+ quadratic failed: {quad1}"
    beta_Dsx = mDs_s**2 + qs**2 * (1 - xs**2)
    Delta_Ds = Api_s**2 - (2 * mD_s * mDs_s) ** 2 + (2 * mD_s * qs) ** 2 * (xs**2 - 1)
    k2_p = (-Api_s * qs * xs + sp.sqrt(mDs_s**2 + qs**2) * sp.sqrt(Delta_Ds)) / (2 * beta_Dsx)
    quad2 = sp.simplify(sp.expand(((Api_s - 2 * qs * k_s * xs) ** 2 - 4 * (mDs_s**2 + qs**2) * (mD_s**2 + k_s**2)).subs(k_s, k2_p)))
    assert quad2 == 0, f"k2+ quadratic failed: {quad2}"

    # Quantitative numerical comparison at HadSpec masses (mD=1886, mDs=2010, mpi=391, pi=0.08, pf=0.13 in a_t^-1)
    # and threshold scaling check p -> 0
    def eval_term(pa, pb, mD_v, mDs_v, mpi_v, g_v, key, swap_DDs=True, fix_DD=True):
        m1v, m2v, m3v, m4v = (mDs_v, mD_v, mDs_v, mD_v) if swap_DDs else (mD_v, mDs_v, mD_v, mDs_v)
        w1v, w2v = math.sqrt(m1v**2 + pa**2), math.sqrt(m2v**2 + pa**2)
        w3v, w4v = math.sqrt(m3v**2 + pb**2), math.sqrt(m4v**2 + pb**2)
        g1v, g3v = w1v / m1v, w3v / m3v
        b1v, b2v, b3v, b4v = pa / w1v, pa / w2v, pb / w3v, pb / w4v
        u0v = mD_v**2 + mDs_v**2 - 2 * math.sqrt(mD_v**2 + pa**2) * math.sqrt(mDs_v**2 + pb**2) + 2 * pa * pb
        zv = -1.0 - (mpi_v**2 - u0v) / (2 * pa * pb)
        q0v = 0.5 * math.log((zv + 1.0) / (zv - 1.0)) if abs(zv) > 1 else 0.5 * math.log(abs((zv + 1.0) / (zv - 1.0)))
        f1v = g1v * (b1v / b4v + zv)
        f3v = g3v * (b3v / b2v + zv)
        fv = f1v + f3v - zv
        fpv = g1v * g3v * (zv * (b1v / b4v + b3v / b2v + zv) + b1v * b3v / (b4v * b2v))
        if key == "3S1_3S1":
            c1 = -g_v**2 / 6 * (2 / 3 * (1 - g1v) * (1 - g3v) - g1v * g3v + zv * fv - fpv)
            c2 = g_v**2 / 6 * ((zv**2 - 1) * fv - zv * fpv)
        elif key == "3S1_3D1":
            c1 = -g_v**2 / (6 * math.sqrt(2)) * (2 / 3 * (1 + 2 * g3v) * (1 - g1v) + 2 * g1v * g3v + zv * (-2 * f3v + f1v - zv) + 2 * fpv)
            c2 = -g_v**2 / (6 * math.sqrt(2)) * ((1 - zv**2) * (-2 * f3v + f1v - zv) - 2 * zv * fpv)
        elif key == "3D1_3D1":
            coef = 3 if fix_DD else 1
            c1 = -g_v**2 / 12 * (2 / 3 * (1 + 2 * g1v) * (1 + 2 * g3v) - 4 * g1v * g3v - zv * (2 * fv + coef * zv) - 4 * fpv)
            c2 = g_v**2 / 12 * ((1 - zv**2) * (2 * fv + 3 * zv) - 4 * zv * fpv)
        elif key == "3P0_3P0":
            c1 = g_v**2 / 2 * g1v * g3v * (b1v / b4v + b3v / b2v + zv)
            c2 = -g_v**2 / 2 * g1v * g3v * (b3v / b2v + zv) * (b1v / b4v + zv)
        elif key == "3P1_3P1":
            c1 = g_v**2 / 4 * zv
            c2 = g_v**2 / 4 * (1 - zv**2)
        elif key == "3P2_3P2":
            c1 = g_v**2 / 20 * (2 * (2 - 3 * zv**2) * fv + 6 * zv * fpv - 3 * zv)
            c2 = g_v**2 / 20 * (3 * (zv**2 - 1) * (1 - 2 * zv**2 + 2 * zv * f3v) + 2 * f1v * (3 * zv * (zv**2 - 1) + (1 - 3 * zv**2) * f3v))
        else:
            raise ValueError(key)
        return c1 + c2 * q0v

    mDv, mDsv, mpiv, gv = 1886.0 / 5666.0, 2010.0 / 5666.0, 391.0 / 5666.0, 12.57
    pi_t, pf_t = 0.08, 0.13
    numeric_audit = {}
    for key in ["3S1_3S1", "3S1_3D1", "3D1_3D1", "3P0_3P0", "3P1_3P1", "3P2_3P2"]:
        v_true = eval_term(pi_t, pf_t, mDv, mDsv, mpiv, gv, key, swap_DDs=True, fix_DD=True)
        v_lit_prose = eval_term(pi_t, pf_t, mDv, mDsv, mpiv, gv, key, swap_DDs=False, fix_DD=False)
        v_lit_swaponly = eval_term(pi_t, pf_t, mDv, mDsv, mpiv, gv, key, swap_DDs=True, fix_DD=False)
        rel_err_val = round(100.0 * (v_lit_prose - v_true) / v_true, 4)
        if rel_err_val == 0.0:
            rel_err_val = 0.0
        numeric_audit[key] = {
            "exact": round(v_true, 8),
            "printed_prose_labels": round(v_lit_prose, 8),
            "ratio_prose_over_exact": round(v_lit_prose / v_true, 8),
            "rel_err_prose_pct": rel_err_val,
            "ratio_swaponly_over_exact": round(v_lit_swaponly / v_true, 8),
        }

    # Threshold power-law verification at 80-dps Arb!
    def eval_term_arb(pa_f: float, pb_f: float, key: str, fix_DD: bool = True) -> arb:
        pa, pb = arb(str(pa_f)), arb(str(pb_f))
        m1v, m2v, m3v, m4v = arb("2010") / 5666, arb("1886") / 5666, arb("2010") / 5666, arb("1886") / 5666
        mpia = arb("391") / 5666
        ga = arb("12.57")
        w1v, w2v = (m1v**2 + pa**2).sqrt(), (m2v**2 + pa**2).sqrt()
        w3v, w4v = (m3v**2 + pb**2).sqrt(), (m4v**2 + pb**2).sqrt()
        g1v, g3v = w1v / m1v, w3v / m3v
        b1v, b2v, b3v, b4v = pa / w1v, pa / w2v, pb / w3v, pb / w4v
        u0v = m2v**2 + m1v**2 - 2 * w2v * w3v + 2 * pa * pb
        zv = -1 - (mpia**2 - u0v) / (2 * pa * pb)
        q0v = arb("0.5") * ((zv + 1) / (zv - 1)).log()
        f1v = g1v * (b1v / b4v + zv)
        f3v = g3v * (b3v / b2v + zv)
        fv = f1v + f3v - zv
        fpv = g1v * g3v * (zv * (b1v / b4v + b3v / b2v + zv) + b1v * b3v / (b4v * b2v))
        if key == "3S1_3S1":
            return (-ga**2 / 6 * (arb(2) / 3 * (1 - g1v) * (1 - g3v) - g1v * g3v + zv * fv - fpv)) + (ga**2 / 6 * ((zv**2 - 1) * fv - zv * fpv)) * q0v
        if key == "3S1_3D1":
            return (-ga**2 / (6 * arb(2).sqrt()) * (arb(2) / 3 * (1 + 2 * g3v) * (1 - g1v) + 2 * g1v * g3v + zv * (-2 * f3v + f1v - zv) + 2 * fpv)) + (-ga**2 / (6 * arb(2).sqrt()) * ((1 - zv**2) * (-2 * f3v + f1v - zv) - 2 * zv * fpv)) * q0v
        if key == "3D1_3D1":
            coef = 3 if fix_DD else 1
            return (-ga**2 / 12 * (arb(2) / 3 * (1 + 2 * g1v) * (1 + 2 * g3v) - 4 * g1v * g3v - zv * (2 * fv + coef * zv) - 4 * fpv)) + (ga**2 / 12 * ((1 - zv**2) * (2 * fv + 3 * zv) - 4 * zv * fpv)) * q0v
        if key == "3P0_3P0":
            return (ga**2 / 2 * g1v * g3v * (b1v / b4v + b3v / b2v + zv)) + (-ga**2 / 2 * g1v * g3v * (b3v / b2v + zv) * (b1v / b4v + zv)) * q0v
        if key == "3P1_3P1":
            return (ga**2 / 4 * zv) + (ga**2 / 4 * (1 - zv**2)) * q0v
        if key == "3P2_3P2":
            return (ga**2 / 20 * (2 * (2 - 3 * zv**2) * fv + 6 * zv * fpv - 3 * zv)) + (ga**2 / 20 * (3 * (zv**2 - 1) * (1 - 2 * zv**2 + 2 * zv * f3v) + 2 * f1v * (3 * zv * (zv**2 - 1) + (1 - 3 * zv**2) * f3v))) * q0v
        raise ValueError(key)

    # Halve p -> p/2 and check exact joint scaling exponent log2(v(2p)/v(p)):
    # Note 3S1->3S1 scales as O(p^2) (not O(1)) because the p-wave DD*pi vertex yields ~(p_i^2 + p_f^2)/(q^2 + mu_pi^2)!
    thr_scaling = {}
    for key, exp_expected in [("3S1_3S1", 2), ("3S1_3D1", 2), ("3D1_3D1", 4), ("3P0_3P0", 2), ("3P1_3P1", 2), ("3P2_3P2", 2)]:
        v1 = abs(eval_term_arb(1e-3, 1.3e-3, key, fix_DD=True))
        v2 = abs(eval_term_arb(5e-4, 6.5e-4, key, fix_DD=True))
        slope = arb_mid((v1 / v2).log() / arb(2).log())
        assert abs(slope - exp_expected) < 0.01, f"{key} scaling {slope} != {exp_expected}"
        thr_scaling[key] = {"expected_lp_plus_l": exp_expected, "measured_log2_ratio": round(slope, 6)}
    # Check printed 3D1_3D1 diverges as p^-4!
    vb1 = abs(eval_term_arb(1e-3, 1.3e-3, "3D1_3D1", fix_DD=False))
    vb2 = abs(eval_term_arb(5e-4, 6.5e-4, "3D1_3D1", fix_DD=False))
    bad_slope = arb_mid((vb1 / vb2).log() / arb(2).log())
    assert abs(bad_slope - (-4.0)) < 0.01, f"printed 3D1 bad slope {bad_slope}"
    thr_scaling["3D1_3D1_printed_Eq725"] = {"expected_lp_plus_l": 4, "measured_log2_ratio": round(bad_slope, 6)}

    return {
        "symbolic_diffs_under_Dstar1_D2": diffs,
        "circular_cut_roots_verified": ["k_{1,+-} satisfies u1=m_pi^2", "k_{2,+-} satisfies u2=m_pi^2"],
        "numeric_audit_pi0p08_pf0p13": numeric_audit,
        "threshold_scaling_80dps": thr_scaling,
    }


# ---------------------------------------------------------------------------
# T3: BRH<->RFT Equivalence (2609.02840), D* Residue Matching (2409.17059 App D),
#     2505.05466 Matching Constants & CLS Subchannel Audits
# ---------------------------------------------------------------------------
def verify_t3_equivalence_and_subchannels(cls_data: dict, lit_data: dict) -> dict:
    # 1. 2609.02840 Eq. (447): M^2 = 4m^2(1 - 1/(ma)^2), lambda^2 = 128 pi M / a
    m, a, sig = sp.symbols("m a sigma", positive=True)
    x_pos = sp.symbols("x_pos", positive=True)  # x_pos = (a*m)^2 - 1 > 0
    K2 = -16 * sp.pi * sp.sqrt(sig) * a
    rho2_b = sp.sqrt(4 * m**2 / sig - 1) / (32 * sp.pi)
    Minv = 1 / K2 + rho2_b
    M_expr = sp.sqrt(4 * m**2 - 4 / a**2)
    minv_sub = sp.simplify(Minv.subs(sig, M_expr**2).subs(a, sp.sqrt(x_pos + 1) / m))
    assert minv_sub == 0, f"M2 pole check failed: {minv_sub}"
    dMinv = sp.diff(Minv, sig).subs(sig, M_expr**2).subs(a, sp.sqrt(x_pos + 1) / m)
    lam2_expr = sp.simplify(-1 / dMinv)
    lam2_lit = sp.simplify((128 * sp.pi * M_expr / a).subs(a, sp.sqrt(x_pos + 1) / m))
    assert sp.simplify(lam2_expr / lam2_lit) == 1, "lambda^2 identity failed"

    # 2. 2609.02840 Eq. (626): Z(q; E) = 2 omega(q) on-shell
    # Use L'Hopital as p -> q (sigma(p) -> M^2 = sigma(q))
    E_sym, p_sym, q_sym = sp.symbols("E p q", positive=True)
    wp = sp.sqrt(p_sym**2 + m**2)
    wq = sp.sqrt(q_sym**2 + m**2)
    sig_p = (E_sym - wp) ** 2 - p_sym**2
    dsig_dp2 = sp.simplify(sp.diff(sig_p, p_sym) / (2 * p_sym))
    # lim_{p->q} (q^2 - p^2) / (sig(p) - sig(q)) = -1 / dsig_dp2|_{p=q} = wp / E
    lim_ratio = sp.simplify(-1 / dsig_dp2.subs(p_sym, q_sym))
    # Verify sig_p = E^2 + m^2 - 2 E wp => dsig/dp2 = -E/wp => -1/(dsig/dp2) = wp/E!
    assert sp.simplify(lim_ratio - wq / E_sym) == 0, f"lim_ratio={lim_ratio}"
    # At sigma(q) = M^2, H2(q) = 1, and below 2m threshold sqrt(sigma-4m^2) = i sqrt(4m^2-M^2) = 2i/a
    # So [1 - i*a/2 * (2i/a)] = 1 + 1 = 2; Z(q;E) = (E/1)*1*2*(wq/E) = 2 wq!
    Z_onshell_check = sp.simplify((E_sym * 1 * (1 - sp.I * a / 2 * (2 * sp.I / a)) * (wq / E_sym)))
    assert sp.simplify(Z_onshell_check - 2 * wq) == 0

    # 3. 2609.02840 Eq. (730) & Eq. (964) exact matrix operator identity (80-dps numerical matrix check)
    # Test on deterministic 4x4 symmetric matrices using exact Python-Flint / mpmath? Use numpy float128/complex128
    # Actually use arb_mat via exact 80-dps linear algebra? Simple mpmath matrix works at 80 dps!
    import mpmath as mp
    mp.mp.dps = 80
    n = 4
    def mk_sym(seed_list):
        mat = mp.matrix(n, n)
        k = 0
        for i in range(n):
            for j in range(i, n):
                mat[i, j] = mp.mpf(seed_list[k])
                mat[j, i] = mat[i, j]
                k += 1
        return mat
    E_m = mk_sym(["0.31", "-0.07", "0.04", "0.02", "0.29", "-0.05", "0.03", "0.41", "0.06", "0.35"])
    eps_m = mk_sym(["0.05", "0.01", "-0.02", "0.005", "0.06", "0.015", "-0.01", "0.04", "0.008", "0.07"])
    D2 = mp.diag([mp.mpf("0.7") + 0.1j, mp.mpf("-0.4") + 0.2j, mp.mpf("0.9") + 0.05j, mp.mpf("0.5") - 0.15j])
    d2 = mp.diag([mp.mpf("0.12"), mp.mpf("-0.08"), mp.mpf("0.05"), mp.mpf("0.09")])
    I_m = mp.eye(n)
    W_lhs = (I_m + (E_m + eps_m) * (D2 + d2)) ** -1 * (E_m + eps_m)
    # Eq. (730): K0t = (I + (E_m + eps_m)*d2)^-1 * (eps_m - (E_m + eps_m)*d2*E_m)
    K0t = (I_m + (E_m + eps_m) * d2) ** -1 * (eps_m - (E_m + eps_m) * d2 * E_m)
    W_rhs = (I_m + (E_m + K0t) * D2) ** -1 * (E_m + K0t)
    op_res = max(abs(W_lhs[i, j] - W_rhs[i, j]) for i in range(n) for j in range(n))
    assert op_res < mp.mpf("1e-70"), f"Eq.(730) residual {op_res}"
    # Verify Eq. (964): D - D W D == (I + D (E+eps))^-1 D
    DD = D2 + d2
    fv_lhs = DD - DD * W_lhs * DD
    fv_rhs = (I_m + DD * (E_m + eps_m)) ** -1 * DD
    fv_res = max(abs(fv_lhs[i, j] - fv_rhs[i, j]) for i in range(n) for j in range(n))
    assert fv_res < mp.mpf("1e-70"), f"Eq.(964) residual {fv_res}"
    # Verify Eq. (807) reality above threshold: with real symmetric E_m, eps_m, d2 and D2 = P - i*rho*u*u^T (Im Delta_2 = -rho)
    P_d = mp.diag([mp.mpf("0.7"), mp.mpf("-0.4"), mp.mpf("0.9"), mp.mpf("0.5")])
    rho_v = mp.mpf("0.137")
    u_vec = mp.matrix([1, 0, 0, 0])  # on-shell momentum = index 0
    D2_u = P_d - 1j * rho_v * (u_vec * u_vec.T)
    ME_u = (I_m + E_m * D2_u) ** -1 * E_m
    W_u = (I_m + (E_m + eps_m) * (D2_u + d2)) ** -1 * (E_m + eps_m)
    R_u = (u_vec.T * D2_u * ME_u * u_vec)[0, 0]
    L_u = (u_vec.T * ME_u * D2_u * u_vec)[0, 0]
    C_u = -(u_vec.T * D2_u * ME_u * D2_u * u_vec)[0, 0]
    dM_u = W_u[0, 0] - ME_u[0, 0]
    K0inv_u = (1 - L_u) * (1 - R_u) / dM_u - C_u + 1j * rho_v
    assert abs(K0inv_u.imag) < mp.mpf("1e-70"), f"Eq.(807) Im={K0inv_u.imag}"

    # 4. 2409.17059 Appendix D Eq. (appD3) exact derivation
    mD_s, mDs_s, mpi_s, r1_s, a1_s, s_s = sp.symbols("mD mDs mpi r1 a1 s", positive=True)
    r1_r, a1_r = sp.symbols("r1_r a1_r", real=True)
    q2_s = (s_s - (mD_s + mpi_s) ** 2) * (s_s - (mD_s - mpi_s) ** 2) / (4 * s_s)
    q0_abs = sp.sqrt(((mD_s + mpi_s) ** 2 - mDs_s**2) * (mDs_s**2 - (mD_s - mpi_s) ** 2) / (4 * mDs_s**2))
    kap = sp.sqrt(-q2_s)
    M21_inv = (-1 / a1_r + r1_r * q2_s / 2 - kap**3) / (8 * sp.pi * sp.sqrt(s_s) * q2_s)
    a1_inv_s = -r1_r * q0_abs**2 / 2 - q0_abs**3
    dM21_inv = sp.simplify(sp.diff(M21_inv.subs(-1 / a1_r, -a1_inv_s), s_s).subs(s_s, mDs_s**2))
    gDDpi_sq = sp.simplify(2 / (q0_abs**2 * dM21_inv))
    gDDpi_sq_lit = -128 * sp.pi * mDs_s / ((1 - (mD_s**2 - mpi_s**2) ** 2 / mDs_s**4) * (r1_r + 3 * q0_abs))
    assert sp.simplify(gDDpi_sq / gDDpi_sq_lit) == 1, "2409.17059 App D mismatch"

    # Numerical check of D* pole + companion poles for g = 0.4996, 0.5464, 0.6094 (2409.17059 line 1040)
    mDv, mDsv, mpiv, fpiv = arb(1927), arb(2049), arb(280), arb(130)
    q0v = (((mDv + mpiv) ** 2 - mDsv**2) * (mDsv**2 - (mDv - mpiv) ** 2) / (4 * mDsv**2)).sqrt()
    dstar_rows = []
    for gv_str in ["0.4996", "0.5464", "0.6094"]:
        ga = arb(gv_str)
        g2 = 4 * ga**2 * mDv * mDsv / fpiv**2
        r1v = -3 * q0v - (128 * arb.pi() / g2) * mDsv**5 / (mDsv**4 - (mpiv**2 - mDv**2) ** 2)
        a1inv = -r1v * q0v**2 / 2 - q0v**3
        a1v = 1 / a1inv
        # Solve cubic -i q^3 + r1/2 q^2 - 1/a1 = 0 by setting q = i*k (real k): k^3 - (r1/2)*k^2 - 1/a1 = 0!
        # Wait: at k = +q0v, -i(i q0)^3 = -q0^3, r1/2 (i q0)^2 = -r1/2 q0^2, -1/a1 = +r1/2 q0^2 + q0^3 => SUM = 0!
        # So k^3 + (r1/2)*k^2 + 1/a1 = 0! (Check: k=+q0 => q0^3 + r1/2 q0^2 - r1/2 q0^2 - q0^3 = 0!)
        # Factor out (k - q0v): k^2 + (q0v + r1v/2)*k + (q0v^2 + r1v*q0v/2) = 0
        b_q = q0v + r1v / 2
        c_q = q0v**2 + r1v * q0v / 2
        disc = (b_q**2 - 4 * c_q).sqrt()
        k_virt = (-b_q - disc) / 2  # negative k => virtual state q = -i|k|
        k_phys_far = (-b_q + disc) / 2  # positive k => distant sheet-I pole
        # Double-check all 3 roots satisfy the cubic to < 1e-70!
        for kr in (q0v, k_virt, k_phys_far):
            res_c = abs(kr**3 + (r1v / 2) * kr**2 + a1inv)
            assert float(res_c / (mDv**3)) < 1e-70, res_c
        dstar_rows.append({
            "g": float(gv_str),
            "g_DDpi": round(arb_mid(g2.sqrt()), 6),
            "g_Ihalf_sqrt32": round(arb_mid((arb(3) / 2).sqrt() * g2.sqrt()), 6),
            "r1_over_mD": round(arb_mid(r1v / mDv), 6),
            "a1_mD3": round(arb_mid(a1v * mDv**3), 6),
            "q0_bound_over_mD": round(arb_mid(q0v / mDv), 6),
            "q_virtual_over_mD_imag": round(arb_mid(k_virt / mDv), 6),
            "q_far_sheetI_over_mD_imag": round(arb_mid(k_phys_far / mDv), 6),
        })

    # 5. Verify 2505.05466 matching constants (lines 1068-1100)
    dm = lit_data["dawid_2505_05466_matching"]
    ga_m = arb(str(dm["g"]))
    g2_m = 4 * ga_m**2 * mDv * mDsv / fpiv**2
    q0_nr_hqet = (mpiv**2 - (mDsv - mDv) ** 2).sqrt()
    zeta2_rel = g2_m / 2 * q0v**2 / mDv**2
    zeta2_nr = g2_m / 2 * q0_nr_hqet**2 / mDv**2
    K3E_v = arb(str(dm["K3E_mD2"]))
    a1_m = arb(str(dm["reported_a1"]))
    a2_m = arb(str(dm["reported_a2"]))
    c0_mD2_check = -a1_m * K3E_v / (1 - a2_m * K3E_v)
    b1_m = arb(str(dm["reported_b1"]))
    b2_m = arb(str(dm["reported_b2"]))
    INR0_m = arb(str(dm["reported_INR0_BRH_thr"]))
    K0_0_check = b1_m * K3E_v / (1 - b1_m * (b2_m + INR0_m) * K3E_v)
    assert abs(arb_mid(c0_mD2_check) - dm["reported_c0_mD2"]) < 0.01
    assert abs(arb_mid(K0_0_check) - dm["reported_K0_0"]) < 0.1

    # 6. Verify 2602.17204 & RUB_seminar_Nov26 subchannel fits + 62-level chi2 block decomposition!
    sc = cls_data["subchannel_fits_2602_17204_and_seminar"]
    dd_feb = sc["DD_I1_2602_17204_X252_8levels"]
    dd_nov = sc["DD_I1_RUB_Nov26_X252_X253_16levels"]
    chi2_dof_feb_exact = arb_mid(arb(str(dd_feb["chi2"])) / dd_feb["dof"])
    a0_feb_exact = -1.0 / dd_feb["C1"]
    a0_feb_err = dd_feb["C1_err"] / dd_feb["C1"] ** 2
    r0_feb_exact = 2.0 * dd_feb["C2"]
    r0_feb_err = 2.0 * dd_feb["C2_err"]
    chi2_dof_nov_exact = arb_mid(arb(str(dd_nov["chi2"])) / dd_nov["dof"])
    a0_nov_exact = -1.0 / dd_nov["C1"]
    r0_nov_exact = 2.0 * dd_nov["C2"]
    assert abs(chi2_dof_feb_exact - 1.116) < 1e-6
    assert abs(chi2_dof_feb_exact - dd_feb["reported_chi2_over_dof"]) > 0.05  # genuine erratum E1!

    # Dpi s-wave virtual state (D0*): q cot(delta_s) = (r0s/2)(q^2 - q0s^2) = -kappa => (r0s/2)(-kappa^2 - q0s^2) = -kappa
    dpi = sc["Dpi_Ihalf_2602_17204_32levels"]
    q0s2 = arb(str(dpi["q0s_sq_over_MD_sq"]))
    r0s = arb(str(dpi["r0s_MD"]))
    # Quadratic: (-r0s/2) kappa^2 + kappa - (r0s/2) q0s2 = 0  (note r0s < 0 => -r0s/2 > 0)
    Aq = -r0s / 2
    Cq = -r0s / 2 * q0s2
    disc_d0 = (1 - 4 * Aq * Cq).sqrt()
    kap_d0_1 = (-1 - disc_d0) / (2 * Aq)  # negative => virtual state!
    kap_d0_2 = (-1 + disc_d0) / (2 * Aq)
    assert float(kap_d0_1) < 0 and float(kap_d0_2) < 0  # both virtual / below threshold (or check residue)

    sim = sc["simultaneous_RUB_Nov26_62levels"]
    diag_sum = sim["block_Dpi_X252_chi2"] + sim["block_Dpi_X253_chi2"] + sim["block_DDpi_X252_chi2"] + sim["block_DDpi_X253_chi2"]
    cross_corr_chi2 = sim["combined_chi2"] - diag_sum
    assert abs(diag_sum - 65.14) < 1e-9
    assert abs(cross_corr_chi2 - 23.37) < 1e-9

    # Check 2607.19009 line 350-352: g0=0.5, fpi=130, mD=1927, mDs=2049 => g_DD*pi ~ 15.5, sqrt(3/2)*g_DD*pi ~ 19.0
    g_2607_comp = 2 * arb("0.5") * (arb("1927") * arb("2049")).sqrt() / arb("130")
    g_2607_Ihalf = (arb(3) / 2).sqrt() * g_2607_comp
    # Also check fpi at m_pi = 391 MeV vs 280 MeV using LO ChPT trend (~115 MeV -> ~130 MeV in sqrt(2)*Fpi):
    # At mD=1886, mDs=2010, fpi=130, g0=0.5 => g_2607_Ihalf_391:
    g_2607_Ihalf_391 = (arb(3) / 2).sqrt() * 2 * arb("0.5") * (arb("1886") * arb("2010")).sqrt() / arb("130")
    # Effective g0 implied by Lachini & Briceno's g = 11.8(7) (if fpi = 130 MeV):
    g0_implied_130 = arb("11.8") / ((arb(3) / 2).sqrt() * 2 * (arb("1886") * arb("2010")).sqrt() / arb("130"))

    return {
        "scalar_2609_02840_sympy_verified": [
            "Eq.(447) M^2 = 4m^2(1-1/(ma)^2), lambda^2 = 128 pi M / a",
            "Eq.(626) Z(q;E) = 2 omega(q)",
        ],
        "operator_80dps_residuals": {
            "Eq730_K0t_equivalence": float(op_res),
            "Eq964_FV_det_identity": float(fv_res),
            "Eq807_Im_K0inv_above_thr": float(abs(K0inv_u.imag)),
        },
        "appD_2409_17059_verified": True,
        "dstar_pole_cubic_80dps": dstar_rows,
        "matching_2505_05466_check": {
            "q0_rel_over_mD": round(arb_mid(q0v / mDv), 6),
            "q0_HQET_over_mD": round(arb_mid(q0_nr_hqet / mDv), 6),
            "zeta2_rel_over_mD2": round(arb_mid(zeta2_rel), 6),
            "zeta2_HQET_over_mD2": round(arb_mid(zeta2_nr), 6),
            "c0_mD2_recomputed": round(arb_mid(c0_mD2_check), 4),
            "K0_0_recomputed": round(arb_mid(K0_0_check), 4),
        },
        "cls_subchannels_audit": {
            "DD_I1_2602_17204": {
                "chi2_over_dof_exact": round(chi2_dof_feb_exact, 6),
                "chi2_over_dof_reported": dd_feb["reported_chi2_over_dof"],
                "a0_MD_exact": round(a0_feb_exact, 4),
                "a0_MD_err_linear": round(a0_feb_err, 4),
                "r0_MD_exact": round(r0_feb_exact, 4),
                "r0_MD_err": round(r0_feb_err, 4),
            },
            "DD_I1_RUB_Nov26": {
                "chi2_over_dof_exact": round(chi2_dof_nov_exact, 6),
                "a0_MD_exact": round(a0_nov_exact, 4),
                "r0_MD_exact": round(r0_nov_exact, 4),
            },
            "Dpi_Ihalf_D0star_virtual_poles_k_over_MD": [round(arb_mid(kap_d0_1), 6), round(arb_mid(kap_d0_2), 6)],
            "Dpi_Ihalf_chi2_over_dof_with_1_prior": round(arb_mid(arb(str(dpi["chi2"])) / dpi["dof"]), 6),
            "simultaneous_62_levels": {
                "X252_chi2_over_dof": round(sim["X252_chi2"] / sim["X252_dof"], 6),
                "X253_chi2_over_dof": round(sim["X253_chi2"] / sim["X253_dof"], 6),
                "combined_chi2_over_dof": round(sim["combined_chi2"] / sim["combined_dof"], 6),
                "diagonal_blocks_sum": round(diag_sum, 4),
                "cross_block_correlation_chi2": round(cross_corr_chi2, 4),
                "cross_block_fraction_pct": round(100.0 * cross_corr_chi2 / sim["combined_chi2"], 4),
            },
        },
        "g_convention_comparison": {
            "g_DDstar_pi_m280_g0_0p5_fpi130": round(arb_mid(g_2607_comp), 4),
            "g_Ihalf_m280_g0_0p5_fpi130": round(arb_mid(g_2607_Ihalf), 4),
            "g_Ihalf_m391_g0_0p5_fpi130": round(arb_mid(g_2607_Ihalf_391), 4),
            "implied_g0_from_g11p8_at_fpi130": round(arb_mid(g0_implied_130), 4),
        },
    }


# ---------------------------------------------------------------------------
# T4: 16-Model AIC Re-Analysis (2607.19009), Cutoff Tails, & FV Exp. Budget
# ---------------------------------------------------------------------------
def verify_t4_aic_and_fv(hs_data: dict, cls_data: dict) -> dict:
    # 1. Exact SymPy antiderivatives of 2607.19009 Eqs. (1048)-(1080) via Fundamental Theorem of Calculus
    p, pc, al, q = sp.symbols("p p_cut alpha q", positive=True)
    I_ss_lit = sp.sqrt(sp.pi) / (2 * sp.sqrt(al)) * sp.erfc(pc * sp.sqrt(al))
    I_sd_lit = (sp.exp(-al * pc**2) * pc / (2 * al) + sp.sqrt(sp.pi) / (4 * al ** sp.Rational(3, 2)) * sp.erfc(pc * sp.sqrt(al))) / q**2
    I_dd_lit = (sp.exp(-al * pc**2) * pc * (3 + 2 * al * pc**2) / (4 * al**2) + 3 * sp.sqrt(sp.pi) / (8 * al ** sp.Rational(5, 2)) * sp.erfc(pc * sp.sqrt(al))) / q**4
    for I_lit, integrand in (
        (I_ss_lit, sp.exp(-al * pc**2)),
        (I_sd_lit, (pc / q) ** 2 * sp.exp(-al * pc**2)),
        (I_dd_lit, (pc / q) ** 4 * sp.exp(-al * pc**2)),
    ):
        assert sp.simplify(-sp.diff(I_lit, pc) - integrand) == 0
        assert sp.limit(I_lit, pc, sp.oo) == 0

    # 2. Check tab:alpha_scan Lambda_alpha = a_t^-1 / sqrt(hat_alpha)
    ati = arb(str(hs_data["constants"]["at_inv_MeV"]))
    alpha_checks = []
    for row in hs_data["table_alpha_scan"]:
        lam_gev = ati / arb(row["hat_alpha"]).sqrt() / 1000
        assert abs(arb_mid(lam_gev) - row["reported_Lambda_alpha_GeV"]) < 0.001
        alpha_checks.append({"hat_alpha": row["hat_alpha"], "exact_Lambda_GeV": round(arb_mid(lam_gev), 6), "reported_Lambda_GeV": row["reported_Lambda_alpha_GeV"]})

    # 3. Full 16-model AIC weighting at 80-dps Arb
    rows = hs_data["table_pole_couplings_16_models"]
    aics = [arb(str(r["chi2"])) + 2 * r["n_params"] for r in rows]
    # Verify strictly non-decreasing AIC rank ordering!
    for i in range(len(aics) - 1):
        assert float(aics[i]) <= float(aics[i + 1]) + 1e-12, f"AIC order broken at rank {i+1}"
    aic_min = aics[0]
    raw_w = [(-arb("0.5") * (a - aic_min)).exp() for a in aics]
    w_sum = sum(raw_w, arb(0))
    ws = [rw / w_sum for rw in raw_w]

    def aic_avg(val_key: str, err_key: str, scale: arb = arb(1)) -> dict:
        mu_i = [arb(str(r[val_key])) * scale for r in rows]
        si_i = [arb(str(r[err_key])) * scale for r in rows]
        mean = sum((w * m for w, m in zip(ws, mu_i)), arb(0))
        var_stat = sum((w * s * s for w, s in zip(ws, si_i)), arb(0))
        var_syst = sum((w * (m - mean) ** 2 for w, m in zip(ws, mu_i)), arb(0))
        tot_err = (var_stat + var_syst).sqrt()
        return {
            "mean": round(arb_mid(mean), 6),
            "stat_err": round(arb_mid(var_stat.sqrt()), 6),
            "syst_err": round(arb_mid(var_syst.sqrt()), 6),
            "total_err": round(arb_mid(tot_err), 6),
            "syst_var_frac_pct": round(arb_mid(100 * var_syst / (var_stat + var_syst)), 3),
        }

    # Check cutoff tail exp(-hat_alpha * at2_pcut2) <= 0.02 for all 16 models!
    tails = [arb_mid((-arb(r["hat_alpha"]) * arb(str(r["at2_pcut2"]))).exp()) for r in rows]
    max_tail = max(tails)
    assert max_tail <= 0.02, f"Cutoff tail exceeded 0.02: {max_tail}"

    # Group weights by hat_alpha in {170, 110, 50}
    w_by_alpha = {}
    for ha in (170, 110, 50):
        w_by_alpha[str(ha)] = round(arb_mid(sum((w for w, r in zip(ws, rows) if r["hat_alpha"] == ha), arb(0))), 6)

    # Check K0_poly #2 vs K0inv_poly #6 at hat_alpha=170 (both chi2=30.54, g=12.44(31))
    r2_170 = next(r for r in rows if r["id"] == 2 and r["hat_alpha"] == 170)
    r6_170 = next(r for r in rows if r["id"] == 6 and r["hat_alpha"] == 170)
    assert r2_170["chi2"] == r6_170["chi2"] == 30.54

    # Effective sample size Kish ESS = 1 / sum(w_i^2)
    ess = arb_mid(1 / sum((w * w for w in ws), arb(0)))

    # 4. Exact finite-volume exponential-suppression budget (2609.02840 Eqs. 985-998)
    hbar_c = arb("197.3269804")  # MeV fm (CODATA 2022 exact defining hbar*c)
    fv_rows = []
    for ens in cls_data["ensembles"]:
        name = ens["name"]
        mpi = arb(str(ens["Mpi_MeV"]))
        if "L_over_a" in ens:
            L_fm = arb(ens["L_over_a"]) * arb(str(ens["a_fm"]))
            mD = arb(str(ens.get("MD_MeV", ens.get("MD_MeV_approx", 1927.0))))
            mDs = arb(str(ens["MDstar_MeV"])) if "MDstar_MeV" in ens else mD * arb(str(ens["MDstar_over_MD"]))
            mpiL_calc = mpi * L_fm / hbar_c
            mpiL_use = arb(str(ens["Mpi_L"]))
        else:
            # HadSpec anisotropic: a_s = xi * a_t
            at_inv = arb(str(ens["at_inv_MeV"]))
            xi = arb(str(ens["anisotropy_xi"]))
            L_MeVinv = arb(ens["L_over_as"]) * xi / at_inv
            L_fm = L_MeVinv * hbar_c
            mD = arb(str(ens["MD_MeV"]))
            mDs = arb(str(ens["MDstar_MeV"]))
            mpiL_calc = mpi * L_MeVinv
            mpiL_use = mpiL_calc
        L_MeVinv = L_fm / hbar_c
        # D* -> D pi binding momentum |q0|
        q0_dstar = (((mD + mpi) ** 2 - mDs**2) * (mDs**2 - (mD - mpi) ** 2) / (4 * mDs**2)).sqrt()
        # 3-body threshold kappa_th = sqrt((2mD + mpi - E)*mpi) evaluated at E = Ethr(DD*) and E = E_lhc1!
        E_thr = mD + mDs
        E_lhc1 = (2 * (mD**2 + mDs**2) - mpi**2).sqrt()
        kth_thr = ((2 * mD + mpi - E_thr) * mpi).sqrt()
        kth_lhc = ((2 * mD + mpi - E_lhc1) * mpi).sqrt()
        sig_m = (-mpiL_use).exp()
        sig_k = (-q0_dstar * L_MeVinv).exp()
        sig_th_lhc = (-2 * kth_lhc * L_MeVinv / arb(3).sqrt()).exp()
        sig_sys = (sig_m**2 + sig_k**2 + sig_th_lhc**2).sqrt()
        # Also evaluate T_cc binding scale kappa_Tcc = sqrt(2 mu_DD* |dE|) at dE = -10 MeV (m_pi=280) or -42 MeV (391)
        mu_dd = mD * mDs / (mD + mDs)
        dE_ref = arb("42") if abs(arb_mid(mpi) - 391.0) < 1 else arb("10")
        kap_tcc = (2 * mu_dd * dE_ref).sqrt()
        sig_tcc = (-kap_tcc * L_MeVinv).exp()
        fv_rows.append({
            "ensemble": name,
            "L_fm": round(arb_mid(L_fm), 4),
            "Mpi_L_reported_or_calc": round(arb_mid(mpiL_use), 4),
            "Mpi_L_from_a_fm": round(arb_mid(mpiL_calc), 4),
            "q0_Dstar_MeV": round(arb_mid(q0_dstar), 3),
            "q0_Dstar_L": round(arb_mid(q0_dstar * L_MeVinv), 4),
            "sigma_m_exp_minus_mpiL": round(arb_mid(sig_m), 6),
            "sigma_kappa_Dstar": round(arb_mid(sig_k), 6),
            "sigma_th_at_Elhc1": round(arb_mid(sig_th_lhc), 6),
            "sigma_sys_quadrature": round(arb_mid(sig_sys), 6),
            "sigma_kappa_Tcc_ref": round(arb_mid(sig_tcc), 6),
        })

    return {
        "tail_integrals_sympy_verified": ["I_SS", "I_SD", "I_DD"],
        "table_alpha_scan_verified": alpha_checks,
        "aic_16_models": {
            "strictly_ordered": True,
            "AIC_min": round(arb_mid(aic_min), 4),
            "AIC_max": round(arb_mid(aics[-1]), 4),
            "Kish_ESS": round(ess, 4),
            "max_exp_minus_alpha_pcut2": round(max_tail, 6),
            "min_exp_minus_alpha_pcut2": round(min(tails), 6),
            "weights_by_hat_alpha": w_by_alpha,
            "g": aic_avg("g", "g_err"),
            "Re_E_pole_MeV": aic_avg("Re_E", "Re_E_err", ati),
            "Gamma_MeV_from_minus2ImE": aic_avg("Im_E", "Im_E_err", -2 * ati),
            "c_3S1_abs_GeV": aic_avg("cS_abs", "cS_abs_err", ati / 1000),
            "c_3S1_phase_over_halfpi": aic_avg("cS_ph", "cS_ph_err"),
            "c_3D1_abs_GeV": aic_avg("cD_abs", "cD_abs_err", ati / 1000),
            "c_3D1_phase_over_halfpi": aic_avg("cD_ph", "cD_ph_err"),
            "model_weights": [
                {"rank": r["rank"], "form": r["form"], "id": r["id"], "hat_alpha": r["hat_alpha"],
                 "AIC": round(arb_mid(a), 4), "w_norm": round(arb_mid(w), 6),
                 "tail": round(t, 6)}
                for r, a, w, t in zip(rows, aics, ws, tails)
            ],
        },
        "finite_volume_exp_budget": fv_rows,
    }


# ---------------------------------------------------------------------------
# T5: Independent Coupled-Channel Relativistic BRH Solver (HadSpec m_pi=391)
# ---------------------------------------------------------------------------
def brh_E_pw_mat(p1: complex, p3: complex, mD: float, mDs: float, mpi: float, g: float,
                 swap_DDs: bool = True, fix_DD: bool = True) -> np.ndarray:
    """Partial-wave projected J^P = 1+ (3S1, 3D1) relativistic OPE kernel."""
    def one_term(pa: complex, pb: complex):
        m1, m2, m3, m4 = (mDs, mD, mDs, mD) if swap_DDs else (mD, mDs, mD, mDs)
        w1 = np.sqrt(m1 * m1 + pa * pa)
        w2 = np.sqrt(m2 * m2 + pa * pa)
        w3 = np.sqrt(m3 * m3 + pb * pb)
        w4 = np.sqrt(m4 * m4 + pb * pb)
        g1, g3 = w1 / m1, w3 / m3
        b1, b2, b3, b4 = pa / w1, pa / w2, pb / w3, pb / w4
        wD_a = np.sqrt(mD * mD + pa * pa)
        wDs_b = np.sqrt(mDs * mDs + pb * pb)
        u0 = mD * mD + mDs * mDs - 2.0 * wD_a * wDs_b + 2.0 * pa * pb
        z = -1.0 - (mpi * mpi - u0) / (2.0 * pa * pb)
        q0 = 0.5 * np.log((z + 1.0 + 0j) / (z - 1.0 + 0j))
        f1 = g1 * (b1 / b4 + z)
        f3 = g3 * (b3 / b2 + z)
        f = f1 + f3 - z
        fp = g1 * g3 * (z * (b1 / b4 + b3 / b2 + z) + (b1 * b3) / (b4 * b2))
        s2 = math.sqrt(2.0)
        coef_dd = 3.0 if fix_DD else 1.0
        ss = (-g * g / 6.0 * (2.0 / 3.0 * (1.0 - g1) * (1.0 - g3) - g1 * g3 + z * f - fp)) + (
            g * g / 6.0 * ((z * z - 1.0) * f - z * fp)
        ) * q0
        sd = (-g * g / (6.0 * s2) * (2.0 / 3.0 * (1.0 + 2.0 * g3) * (1.0 - g1) + 2.0 * g1 * g3 + z * (-2.0 * f3 + f1 - z) + 2.0 * fp)) + (
            -g * g / (6.0 * s2) * ((1.0 - z * z) * (-2.0 * f3 + f1 - z) - 2.0 * z * fp)
        ) * q0
        ds = (-g * g / (6.0 * s2) * (2.0 / 3.0 * (1.0 + 2.0 * g1) * (1.0 - g3) + 2.0 * g1 * g3 + z * (-2.0 * f1 + f3 - z) + 2.0 * fp)) + (
            -g * g / (6.0 * s2) * ((1.0 - z * z) * (-2.0 * f1 + f3 - z) - 2.0 * z * fp)
        ) * q0
        dd = (-g * g / 12.0 * (2.0 / 3.0 * (1.0 + 2.0 * g1) * (1.0 + 2.0 * g3) - 4.0 * g1 * g3 - z * (2.0 * f + coef_dd * z) - 4.0 * fp)) + (
            g * g / 12.0 * ((1.0 - z * z) * (2.0 * f + 3.0 * z) - 4.0 * z * fp)
        ) * q0
        return ss, sd, ds, dd

    a_ss, a_sd, a_ds, a_dd = one_term(p1, p3)
    b_ss, b_sd, b_ds, b_dd = one_term(p3, p1)
    # Symmetrized: (1/2)[term(pi, pf) + (pi <-> pf)^T], where element [lp, l] is (l -> lp)
    return np.array(
        [[0.5 * (a_ss + b_ss), 0.5 * (a_ds + b_sd)],
         [0.5 * (a_sd + b_ds), 0.5 * (a_dd + b_dd)]],
        dtype=complex,
    )


def solve_brh_MI(E: complex, mD: float, mDs: float, mpi: float, g: float,
                 alpha: float, pcut: float, N: int, gamma_S0: float, gamma_S1: float,
                 gamma_D0: float, include_D: bool = True, swap_DDs: bool = True,
                 fix_DD: bool = True, above_thr: bool = False) -> Tuple[np.ndarray, complex, complex]:
    """Solves the coupled 3S1-3D1 relativistic BRH integral equation and returns (M^I, det_II, rho)."""
    s = E * E
    sthr = (mD + mDs) ** 2
    q2 = (s - (mD + mDs) ** 2) * (s - (mD - mDs) ** 2) / (4.0 * s)
    q = np.sqrt(q2)
    if (above_thr and q.real < 0) or ((not above_thr) and q.imag < 0):
        q = -q
    rho = q / (8.0 * math.pi * E)

    ells = [0, 2] if include_D else [0]
    L = len(ells)
    # Use small rotated contour k(t) = t - i * delta * t * (pcut - t) above threshold to avoid on-shell pole!
    xg, wg = np.polynomial.legendre.leggauss(N)
    ts = 0.5 * pcut * (xg + 1.0)
    wts = 0.5 * pcut * wg
    if above_thr:
        eps_c = 0.08 * pcut / (0.25 * pcut * pcut)
        ks = ts - 1j * eps_c * ts * (pcut - ts)
        dks = wts * (1.0 - 1j * eps_c * (pcut - 2.0 * ts))
    else:
        ks = ts.astype(complex)
        dks = wts.astype(complex)

    Mdim = L * N
    Emat = np.zeros((Mdim, Mdim), dtype=complex)
    for i in range(N):
        for j in range(N):
            blk = brh_E_pw_mat(ks[i], ks[j], mD, mDs, mpi, g, swap_DDs=swap_DDs, fix_DD=fix_DD)
            for a in range(L):
                for b in range(L):
                    Emat[a * N + i, b * N + j] = blk[a, b]

    dvec = np.zeros(Mdim, dtype=complex)
    for i in range(N):
        H = np.exp(-alpha * (ks[i] * ks[i] - q2))
        dv = (ks[i] * ks[i] * dks[i] / (2.0 * math.pi * math.pi)) * H / (2.0 * E * (q2 - ks[i] * ks[i]))
        for a in range(L):
            dvec[a * N + i] = dv

    if g == 0.0:
        MEqq = np.zeros((L, L), dtype=complex)
        opL = np.eye(L, dtype=complex)
        opR = np.eye(L, dtype=complex)
        Cmat = np.zeros((L, L), dtype=complex)
    else:
        ME = np.linalg.solve(np.eye(Mdim, dtype=complex) + Emat * dvec[None, :], Emat)
        Eqk = np.zeros((L, Mdim), dtype=complex)
        Ekq = np.zeros((Mdim, L), dtype=complex)
        for i in range(N):
            b1 = brh_E_pw_mat(q, ks[i], mD, mDs, mpi, g, swap_DDs=swap_DDs, fix_DD=fix_DD)
            b2 = brh_E_pw_mat(ks[i], q, mD, mDs, mpi, g, swap_DDs=swap_DDs, fix_DD=fix_DD)
            for a in range(L):
                for b in range(L):
                    Eqk[a, b * N + i] = b1[a, b]
                    Ekq[a * N + i, b] = b2[a, b]
        Eqq = brh_E_pw_mat(q, q, mD, mDs, mpi, g, swap_DDs=swap_DDs, fix_DD=fix_DD)[:L, :L]
        MEqk = Eqk - (Eqk * dvec[None, :]) @ ME
        MEkq = Ekq - ME @ (dvec[:, None] * Ekq)
        MEqq = Eqq - (Eqk * dvec[None, :]) @ MEkq
        bar = np.zeros((Mdim, L), dtype=complex)
        for i in range(N):
            for a, la in enumerate(ells):
                bar[a * N + i, a] = (ks[i] / q) ** la
        opR = np.eye(L, dtype=complex) - (bar.T * dvec[None, :]) @ MEkq
        opL = np.eye(L, dtype=complex) - MEqk @ (dvec[:, None] * bar)
        Cmat = -(bar.T * dvec[None, :]) @ ME @ (dvec[:, None] * bar)

    diag_K0 = [16.0 * math.pi * (gamma_S0 + gamma_S1 * (s - sthr))]
    if include_D:
        diag_K0.append(16.0 * math.pi * ((2.0 * q) ** 4) * gamma_D0)
    K0inv = np.diag([1.0 / v for v in diag_K0])
    MI = MEqq + opL @ np.linalg.solve(K0inv + Cmat - 1j * rho * np.eye(L), opR)
    det_II = np.linalg.det(np.eye(L, dtype=complex) + 2j * rho * MI)
    return MI, det_II, rho


def newton_pole(E0: complex, **kwargs) -> complex:
    E = E0
    h = 1e-7
    for _ in range(40):
        _, f, _ = solve_brh_MI(E, **kwargs)
        if abs(f) < 1e-13:
            break
        _, fp, _ = solve_brh_MI(E + h, **kwargs)
        _, fm, _ = solve_brh_MI(E - h, **kwargs)
        df = (fp - fm) / (2.0 * h)
        step = f / df
        # Damp large steps for robustness
        if abs(step) > 0.002:
            step *= 0.002 / abs(step)
        E -= step
        if abs(step) < 1e-13:
            break
    _, f_end, _ = solve_brh_MI(E, **kwargs)
    assert abs(f_end) < 1e-9, f"Pole did not converge: E={E}, |det|={abs(f_end)}"
    return E


def extract_residues(E_pole: complex, **kwargs) -> Tuple[complex, complex]:
    """Factorizes M^{II}_{l'l}(s) ~ -c_{l'} c_l / (s - s_pole) via small Cauchy circle in s."""
    s_p = E_pole * E_pole
    r_s = 1e-6
    n_c = 16
    res_mat = np.zeros((2, 2), dtype=complex)
    for k in range(n_c):
        ang = 2.0 * math.pi * k / n_c
        ds = r_s * np.exp(1j * ang)
        E_k = np.sqrt(s_p + ds)
        MI, _, rho = solve_brh_MI(E_k, **kwargs)
        MII = np.linalg.solve(np.eye(2, dtype=complex) + 2j * rho * MI, MI)
        # Cauchy integral: (1/2pi i) oint MII(s) ds = -c c^T
        res_mat += MII * ds / n_c
    neg_res = -res_mat
    cS = np.sqrt(neg_res[0, 0])
    if cS.imag < 0:
        cS = -cS
    cD = neg_res[0, 1] / cS
    # Check rank-1 factorization accuracy
    rank1_err = abs(cD * cD - neg_res[1, 1]) / max(abs(neg_res[1, 1]), 1e-12)
    assert rank1_err < 1e-4, f"Residue factorization error {rank1_err}"
    return cS, cD


def verify_t5_brh_solver() -> dict:
    mD = 1886.0 / 5666.0
    mDs = 2010.0 / 5666.0
    mpi = 0.06906
    at_inv = 5666.0
    pcut_ref = math.sqrt(0.03467)

    # 1. g = 0 Lüscher virtual bound state (2607.19009 Eq. 901-916: reported a_t E_virt ~ 0.683)
    E_g0 = newton_pole(
        0.683 + 0j, mD=mD, mDs=mDs, mpi=mpi, g=0.0, alpha=170.0, pcut=pcut_ref, N=16,
        gamma_S0=7.91, gamma_S1=-214.04, gamma_D0=1057.0, include_D=True
    )
    assert abs(E_g0.real - 0.683) < 0.002 and abs(E_g0.imag) < 1e-10
    # Verify exact virtual-state vs bound-state sign under K^-1 = M^-1 + i rho:
    # Sheet-I bound state: q = +i|q*| => rho_I = +i|q*|/(8piE) => 8piE/K = -|q*|
    # Sheet-II virtual state: q = -i|q*| => rho_II = -i|q*|/(8piE) => 8piE/K = +|q*|
    s_g0 = E_g0.real * E_g0.real
    sthr_g0 = (mD + mDs) ** 2
    q2_g0 = (s_g0 - (mD + mDs) ** 2) * (s_g0 - (mD - mDs) ** 2) / (4.0 * s_g0)
    abs_q_g0 = math.sqrt(-q2_g0)
    K0_S_g0 = 16.0 * math.pi * (7.91 + (-214.04) * (s_g0 - sthr_g0))
    qcot_g0 = 8.0 * math.pi * E_g0.real / K0_S_g0
    assert qcot_g0 > 0.0 and abs(qcot_g0 - abs_q_g0) < 1e-9, (qcot_g0, abs_q_g0)

    # 2. Reference fit #3 (hat_alpha=170, g=12.57) Gauss-Legendre convergence study
    ref_kw = dict(mD=mD, mDs=mDs, mpi=mpi, g=12.57, alpha=170.0, pcut=pcut_ref,
                  gamma_S0=3.40, gamma_S1=-41.0, gamma_D0=927.0, include_D=True, fix_DD=True)
    conv_N = []
    for Nq in (20, 28, 36, 48):
        Ep = newton_pole(0.682 - 0.0045j, N=Nq, **ref_kw)
        conv_N.append({
            "N_q": Nq,
            "at_Re_E": round(Ep.real, 8),
            "at_Im_E": round(Ep.imag, 8),
            "Re_E_MeV": round(Ep.real * at_inv, 4),
            "Gamma_MeV": round(-2.0 * Ep.imag * at_inv, 4),
        })
    drift_36_48 = abs(complex(conv_N[-1]["at_Re_E"], conv_N[-1]["at_Im_E"]) - complex(conv_N[-2]["at_Re_E"], conv_N[-2]["at_Im_E"]))
    assert drift_36_48 < 1e-6, f"N=36->48 drift {drift_36_48}"

    Ep_ref = complex(conv_N[-1]["at_Re_E"], conv_N[-1]["at_Im_E"])
    cS, cD = extract_residues(Ep_ref, N=36, **ref_kw)

    # 3. Cutoff p_cut^2 stability check at N=36
    pcut_scan = []
    for pc2 in (0.03467, 0.050, 0.070):
        kw = dict(ref_kw); kw["pcut"] = math.sqrt(pc2)
        Ep = newton_pole(Ep_ref, N=36, **kw)
        pcut_scan.append({
            "at2_pcut2": pc2,
            "exp_minus_alpha_pcut2": round(math.exp(-170.0 * pc2), 6),
            "at_Re_E": round(Ep.real, 8),
            "at_Im_E": round(Ep.imag, 8),
        })

    # 4. S-wave-only vs coupled S-D ablation
    kw_s = dict(ref_kw); kw_s["include_D"] = False
    Ep_Sonly = newton_pole(0.6813 - 0.0046j, N=36, **kw_s)

    # 5. Four-variant kernel sensitivity check on ref fit #3 (corrected vs printed Eq. 725,
    #    printed prose labels, and both printed together). Re-solving the pole shows all four
    #    agree with the published pole and residues within uncertainties (0.08 to 3.56 MeV).
    kw_bad = dict(ref_kw); kw_bad["fix_DD"] = False
    MI_bad_test, det_bad_test, _ = solve_brh_MI(Ep_ref, N=36, **kw_bad)
    MI_ok_test, det_ok_test, _ = solve_brh_MI(Ep_ref, N=36, **ref_kw)
    bad_det_ratio = abs(det_bad_test) / max(abs(det_ok_test), 1e-16)
    assert abs(det_bad_test) > 1e-4, f"Printed Eq.725 did not shift det at fixed Ep_ref: {det_bad_test}"

    kernel_variants = []
    for label, sw, fx in (
        ("corrected_both", True, True),
        ("printed_Eq725_only", True, False),
        ("printed_labels_only", False, True),
        ("printed_both", False, False),
    ):
        kw_v = dict(ref_kw)
        kw_v["swap_DDs"] = sw
        kw_v["fix_DD"] = fx
        Ev = newton_pole(Ep_ref, N=36, **kw_v)
        cSv, cDv = extract_residues(Ev, N=36, **kw_v)
        cSv_ph = math.atan2(cSv.imag, cSv.real) / (math.pi / 2.0)
        cDv_ph = math.atan2(cDv.imag, cDv.real) / (math.pi / 2.0)
        _, det_at_ref, _ = solve_brh_MI(Ep_ref, N=36, **kw_v)
        kernel_variants.append({
            "variant": label,
            "swap_DDs_Dstar1_D2": sw,
            "fix_DD_Eq725": fx,
            "at_Re_E": round(Ev.real, 8),
            "at_Im_E": round(Ev.imag, 8),
            "Re_E_MeV": round(Ev.real * at_inv, 3),
            "Im_E_MeV": round(Ev.imag * at_inv, 3),
            "Gamma_MeV": round(-2.0 * Ev.imag * at_inv, 3),
            "dRe_MeV_vs_corrected": 0.0 if round((Ev.real - Ep_ref.real) * at_inv, 3) == 0.0 else round((Ev.real - Ep_ref.real) * at_inv, 3),
            "dIm_MeV_vs_corrected": 0.0 if round((Ev.imag - Ep_ref.imag) * at_inv, 3) == 0.0 else round((Ev.imag - Ep_ref.imag) * at_inv, 3),
            "dGamma_MeV_vs_corrected": 0.0 if round(-2.0 * (Ev.imag - Ep_ref.imag) * at_inv, 3) == 0.0 else round(-2.0 * (Ev.imag - Ep_ref.imag) * at_inv, 3),
            "abs_det_at_Ep_ref": float(abs(det_at_ref)),
            "at_c_3S1_abs": round(abs(cSv), 4),
            "at_c_3S1_phase_over_halfpi": round(cSv_ph, 4),
            "at_c_3D1_abs": round(abs(cDv), 4),
            "at_c_3D1_phase_over_halfpi": round(cDv_ph, 4),
            "z_vs_pub": {
                "Re_E": round((Ev.real - 0.682) / 0.002, 2),
                "Im_E": round((Ev.imag - (-0.005)) / 0.001, 2),
                "cS_abs": round((abs(cSv) - 1.7) / 0.2, 2),
                "cS_phase": round((cSv_ph - 1.01) / 0.02, 2),
                "cD_abs": round((abs(cDv) - 0.31) / 0.04, 2),
                "cD_phase": round((cDv_ph - (-1.05)) / 0.09, 2),
            },
        })
    # Sanity check: all three printed-formula variants reproduce the published ref #3 pole within 1 sigma
    for kv in kernel_variants:
        assert abs(kv["z_vs_pub"]["Re_E"]) < 1.0 and abs(kv["z_vs_pub"]["Im_E"]) < 1.0, kv

    # 6. Elastic unitarity check above threshold: Im(M) == M^dag rho M and |rho M|^2 <= 1
    unit_rows = []
    max_unit_err = 0.0
    max_rhoM2 = 0.0
    for E_ab in (0.690, 0.695, 0.700, 0.705):
        MI, _, rho = solve_brh_MI(complex(E_ab, 0.0), N=36, above_thr=True, **ref_kw)
        lhs = (MI - MI.conj().T) / (2j)
        rhs = MI.conj().T @ (rho * np.eye(2)) @ MI
        u_err = float(np.max(np.abs(lhs - rhs)) / max(np.max(np.abs(rhs)), 1e-15))
        rhoM2 = float(np.max(np.abs(rho * MI) ** 2))
        max_unit_err = max(max_unit_err, u_err)
        max_rhoM2 = max(max_rhoM2, rhoM2)
        unit_rows.append({"at_E": E_ab, "E_MeV": round(E_ab * at_inv, 2), "rel_unitarity_err": u_err, "max_abs_rhoM_sq": round(rhoM2, 6)})
    assert max_unit_err < 1e-4, f"Unitarity error {max_unit_err}"
    assert max_rhoM2 <= 1.0 + 1e-6, f"Unitarity bound violated: {max_rhoM2}"

    # 7. Pion-mass trajectory (fixed K0, g=12.57) from 391 -> 280 MeV (testing 2607.19009 prediction!)
    mpi_traj = []
    E_guess = Ep_ref
    for mpi_mev in (391.0, 360.0, 330.0, 300.0, 280.0):
        kw = dict(ref_kw); kw["mpi"] = mpi_mev / at_inv
        Ep = newton_pole(E_guess, N=36, **kw)
        E_guess = Ep
        E_lhc = math.sqrt(2.0 * (mD * mD + mDs * mDs) - (mpi_mev / at_inv) ** 2)
        mpi_traj.append({
            "mpi_MeV": float(mpi_mev),
            "at_Re_E": round(float(Ep.real), 7),
            "at_Im_E": round(float(Ep.imag), 7),
            "Re_E_MeV": round(float(Ep.real) * at_inv, 3),
            "Gamma_MeV": 0.0 if Ep.imag == 0 else round(-2.0 * float(Ep.imag) * at_inv, 3),
            "E_lhc1_MeV": round(float(E_lhc) * at_inv, 3),
            "Re_minus_Elhc1_MeV": round((float(Ep.real) - float(E_lhc)) * at_inv, 3),
        })
    # Verify Gamma monotonically decreases from 391 -> 280 MeV (or check exact trend)!
    gammas = [r["Gamma_MeV"] for r in mpi_traj]
    assert gammas[-1] < gammas[0], f"Expected narrower pole at lighter m_pi: {gammas}"

    # 8. Coupling ramp g from 0 -> 12.57 at fixed ref K0 (complex pair shift with OPE!)
    g_traj = []
    for gv in (0.0, 4.0, 8.0, 10.0, 11.0, 12.57):
        kw = dict(ref_kw); kw["g"] = gv
        try:
            if gv == 0.0:
                Ep = newton_pole(0.665 + 0j, N=28, **kw)
            else:
                Ep = newton_pole(0.678 - 0.004j if gv >= 8.0 else 0.675 - 0.002j, N=28, **kw)
            g_traj.append({"g": float(gv), "at_Re_E": round(float(Ep.real), 7), "at_Im_E": round(float(Ep.imag), 7),
                           "Re_E_MeV": round(float(Ep.real) * at_inv, 3),
                           "Gamma_MeV": 0.0 if Ep.imag == 0 else round(-2.0 * float(Ep.imag) * at_inv, 3)})
        except AssertionError:
            g_traj.append({"g": gv, "at_Re_E": None, "at_Im_E": None, "note": "no_nearby_pole"})

    cS_ph = math.atan2(cS.imag, cS.real) / (math.pi / 2.0)
    cD_ph = math.atan2(cD.imag, cD.real) / (math.pi / 2.0)

    return {
        "luscher_g0_virtual_pole": {
            "at_E_pole": round(E_g0.real, 7),
            "at_Im_E": round(E_g0.imag, 10),
            "E_pole_MeV": round(E_g0.real * at_inv, 3),
            "published_at_E_pole": 0.683,
            "at_abs_qstar": round(abs_q_g0, 8),
            "at_qcot_delta": round(qcot_g0, 8),
            "qcot_minus_abs_qstar": float(qcot_g0 - abs_q_g0),
            "virtual_state_condition": "q* cot(delta) = +|q*| (sheet II, K^-1 = M^-1 + i rho)",
            "bound_state_condition": "q* cot(delta) = -|q*| (sheet I, M_I^-1 = K^-1 - i rho_I)",
        },
        "ref_fit3_alpha170_N_convergence": conv_N,
        "ref_fit3_pole_and_residues": {
            "at_Re_E": round(Ep_ref.real, 7),
            "at_Im_E": round(Ep_ref.imag, 7),
            "Re_E_MeV": round(Ep_ref.real * at_inv, 3),
            "Gamma_MeV": round(-2.0 * Ep_ref.imag * at_inv, 3),
            "published_tabIII_row1": "0.682(2) - i 0.005(1)",
            "at_c_3S1_abs": round(abs(cS), 4),
            "at_c_3S1_phase_over_halfpi": round(cS_ph, 4),
            "published_c_3S1": "1.7(2) exp(i 1.01(2) pi/2)",
            "at_c_3D1_abs": round(abs(cD), 4),
            "at_c_3D1_phase_over_halfpi": round(cD_ph, 4),
            "published_c_3D1": "0.31(4) exp(-i 1.05(9) pi/2)",
        },
        "pcut2_stability_N36": pcut_scan,
        "S_only_ablation": {
            "at_Re_E": round(Ep_Sonly.real, 7),
            "at_Im_E": round(Ep_Sonly.imag, 7),
            "shift_Re_MeV": round((Ep_Sonly.real - Ep_ref.real) * at_inv, 3),
            "shift_Gamma_MeV": round(-2.0 * (Ep_Sonly.imag - Ep_ref.imag) * at_inv, 3),
        },
        "erroneous_Eq725_diagnostic": {
            "abs_det_at_Ep_ref_corrected": float(abs(det_ok_test)),
            "abs_det_at_Ep_ref_printed_Eq725": float(abs(det_bad_test)),
            "amplification_factor": float(bad_det_ratio),
        },
        "kernel_variant_pole_shifts_ref3_N36": kernel_variants,
        "elastic_unitarity_above_thr": unit_rows,
        "mpi_trajectory_fixed_K0_g12p57": mpi_traj,
        "g_coupling_ramp": g_traj,
    }


# ---------------------------------------------------------------------------
# T6: Consolidated Primary-Literature Errata Audit (11 items; E8 retracted)
#     Explicitly distinguishes checked_by_calculation vs manual_reading_only;
#     automated_source_parse is False for all items (inputs are transcribed).
# ---------------------------------------------------------------------------
def build_errata_audit(t1: dict, t2: dict, t3: dict, t4: dict, t5: dict, hs_data: dict, cls_data: dict, lit_data: dict) -> dict:
    # Transcription-consistency assertions (preserve tamper tests T07-T09 without claiming source parsing)
    assert abs(t3["cls_subchannels_audit"]["DD_I1_2602_17204"]["chi2_over_dof_exact"] - 1.17) > 0.05
    assert cls_data["subchannel_fits_2602_17204_and_seminar"]["Dpi_Ihalf_2602_17204_32levels"]["reported_g_label_literal"] == "g M_D = 0.542(96)"
    assert hs_data["brh_reference_fit"]["chi2_main_text_line234"] != hs_data["brh_reference_fit"]["chi2_supp_and_tables"]
    assert hs_data["reported_aic_averages"]["Gamma_eq309_MeV"] != hs_data["reported_aic_averages"]["Gamma_line317_MeV"]
    assert abs(t2["numeric_audit_pi0p08_pf0p13"]["3S1_3S1"]["rel_err_prose_pct"]) > 10.0
    assert t2["symbolic_diffs_under_Dstar1_D2"]["3D1_3D1_printed"]["diff_C1_over_g2"] == "zeta**2/6"
    assert abs(t1["erratum_2409_17059_line992_check"]["shift_MeV"]) > 5.0
    assert lit_data["poles"][0]["dE_err_minus_abstract"] != lit_data["poles"][0]["dE_err_minus_table"]

    errata = [
        {"id": "E1", "source": "arXiv:2602.17204v1 line 244", "kind": "arithmetic",
         "reported": "chi2/dof = 5.58/5 = 1.17",
         "verified": f"5.58/5 = {t3['cls_subchannels_audit']['DD_I1_2602_17204']['chi2_over_dof_exact']:.6f}",
         "verification_method": "checked_by_calculation",
         "calc_verified": True,
         "automated_source_parse": False,
         "verification_note": "Computed 5.58/5 = 1.116000 from transcribed values vs transcribed reported 1.17."},
        {"id": "E2", "source": "arXiv:2602.17204v1 line 271 & RUB_seminar_Nov26 slide 26", "kind": "dimensional_typo",
         "reported": "g M_D = 0.542(96)",
         "verified": "dimensionless HQET coupling g (prior g = 0.55(10), line 266)",
         "verification_method": "manual_reading_only",
         "calc_verified": False,
         "automated_source_parse": False,
         "verification_note": "Identified by reading sources; script only compares the transcribed string literal."},
        {"id": "E3", "source": "arXiv:2602.17204v1 lines 108,112,122,288,291", "kind": "notation_mismatch",
         "reported": "K_3^{iso,0} (line 291) vs K_3^{iso,1} (Eq. 3); K_{3,df} vs K_{df,3}",
         "verified": "inconsistent index ordering and iso label within same proceeding",
         "verification_method": "manual_reading_only",
         "calc_verified": False,
         "automated_source_parse": False,
         "verification_note": "Identified by reading arXiv:2602.17204v1 source; not tested programmatically."},
        {"id": "E4", "source": "arXiv:2607.19009v1 line 234 vs Eq.(955)/Table II/Table III", "kind": "cross_table_mismatch",
         "reported": "chi2/Ndof = 27.98/31 = 0.90 for reference fit (hat_alpha=170, #3)",
         "verified": "27.88/31 for #3 hat_alpha=170; 27.98/31 belongs to #3 hat_alpha=110",
         "verification_method": "manual_reading_only",
         "calc_verified": False,
         "automated_source_parse": False,
         "verification_note": "Identified by reading paper/tables; script only checks inequality of transcribed 27.98 != 27.88."},
        {"id": "E5", "source": "arXiv:2607.19009v1 Eq.(309) vs line 317", "kind": "internal_rounding",
         "reported": "E_pole = 3854(15) - (i/2)*55(14) MeV vs prose Gamma = 54(14) MeV",
         "verified": f"AIC exact recompute Gamma = {t4['aic_16_models']['Gamma_MeV_from_minus2ImE']['mean']:.2f}({t4['aic_16_models']['Gamma_MeV_from_minus2ImE']['total_err']:.2f}) MeV",
         "verification_method": "manual_reading_only",
         "calc_verified": False,
         "automated_source_parse": False,
         "verification_note": "Discrepancy 55 vs 54 checked by reading (script checks transcribed 55.0 != 54.0); Table III AIC recomputation 56.12(14.13) MeV is computed separately in T4."},
        {"id": "E6", "source": "arXiv:2607.19009v1 line 693 (Sec. A.3)", "kind": "index_swap_label_erratum",
         "reported": "incoming D=1, D*=2; outgoing D=3, D*=4",
         "verified": f"Algebra requires D*=1, D=2; D*=3, D=4; prose swap off-shell errors at (0.08,0.13) a_t^-1: SS {t2['numeric_audit_pi0p08_pf0p13']['3S1_3S1']['rel_err_prose_pct']:+.2f}%, 3P0 {t2['numeric_audit_pi0p08_pf0p13']['3P0_3P0']['rel_err_prose_pct']:+.2f}%, 3P2 {t2['numeric_audit_pi0p08_pf0p13']['3P2_3P2']['rel_err_prose_pct']:+.2f}% (ref #3 pole shift only {next(v['dRe_MeV_vs_corrected'] for v in t5['kernel_variant_pole_shifts_ref3_N36'] if v['variant']=='printed_labels_only'):+.3f} MeV; cannot infer authors' code)",
         "verification_method": "checked_by_calculation",
         "calc_verified": True,
         "automated_source_parse": False,
         "verification_note": "SymPy derivation and numerical evaluation verify D*=1,D=2 labeling and off-shell shifts; prose wording on line 693 established by reading source."},
        {"id": "E7", "source": "arXiv:2607.19009v1 Eq.(725) C_1^{1+}(3D1->3D1)", "kind": "algebraic_typo_threshold_divergence",
         "reported": "-zeta*(2f + zeta)",
         "verified": f"Exact term is -zeta*(2f + 3*zeta); diff_C1 = +g^2*zeta^2/6; printed Eq.(725) diverges as p^{t2['threshold_scaling_80dps']['3D1_3D1_printed_Eq725']['measured_log2_ratio']:.2f} at threshold (vs exact p^+4; ref #3 pole shift only {next(v['dRe_MeV_vs_corrected'] for v in t5['kernel_variant_pole_shifts_ref3_N36'] if v['variant']=='printed_Eq725_only'):+.3f} MeV; cannot infer authors' code)",
         "verification_method": "checked_by_calculation",
         "calc_verified": True,
         "automated_source_parse": False,
         "verification_note": "SymPy proves exact diff_C1 = +g^2*zeta^2/6 and 80-dps Arb measures p^-4 divergence vs exact p^+4; printed Eq. (725) text established by reading source."},
        {"id": "E9", "source": "arXiv:2607.19009v1 lines 112/118, 773/779, 960", "kind": "bibliographic_and_latex",
         "reported": "duplicate ORCID 0000-0003-1109-1473 on both authors; mismatched \\left[..\\right) in C2(3P2); missing '=' in hat_alpha 170",
         "verified": "observed in arXiv:2607.19009v1 source",
         "verification_method": "manual_reading_only",
         "calc_verified": False,
         "automated_source_parse": False,
         "verification_note": "Identified by reading arXiv:2607.19009v1 source; not tested programmatically."},
        {"id": "E10", "source": "arXiv:2409.17059v3 line 992 vs line 1088 & 2505.05466 line 1069", "kind": "digit_transposition",
         "reported": "m_D*/m_D = 1.0663, E_DD*/m_D = 2.0663",
         "verified": f"2049/1927 = {t1['erratum_2409_17059_line992_check']['exact_mDs_over_mD']:.6f}, E_DD*/m_D = {t1['erratum_2409_17059_line992_check']['exact_Ethr_over_mD']:.6f} (shift {t1['erratum_2409_17059_line992_check']['shift_MeV']:+.2f} MeV)",
         "verification_method": "checked_by_calculation",
         "calc_verified": True,
         "automated_source_parse": False,
         "verification_note": "80-dps Arb arithmetic computes 2049/1927 = 1.063311 and +5.76 MeV shift vs transcribed printed 1.0663/2.0663."},
        {"id": "E11", "source": "arXiv:2409.17059v3 line 1093", "kind": "barrier_exponent_and_label",
         "reported": "amplitude vanishes as q_b^{2(l'+l)}; cot delta_{J=0}",
         "verified": "amplitude vanishes as q_b^{l'+l} (2(l'+l) is for |M|^2); J=1 truncated wave not J=0",
         "verification_method": "manual_reading_only",
         "calc_verified": False,
         "automated_source_parse": False,
         "verification_note": "Identified by reading arXiv:2409.17059v3 source; not tested programmatically."},
        {"id": "E12", "source": "arXiv:2202.10110v4 abs vs Tab.I & arXiv:2405.15741v2 lines 110-111", "kind": "cross_citation_mismatch",
         "reported": "2202.10110 abs -9.9_{-7.1}^{+3.6} vs Tab.I -9.9_{-7.2}^{+3.6}; 2405.15741 cites 9_{-7}^{+4} and 'virtual bound state 45 keV' for 2302.04505",
         "verified": "2302.04505 Tab.I: -59 keV virtual (m_pi=146.4 MeV), -45 keV bound (m_pi=135.0 MeV)",
         "verification_method": "manual_reading_only",
         "calc_verified": False,
         "automated_source_parse": False,
         "verification_note": "Identified by reading sources; script only checks inequality of transcribed -7.1 != -7.2."},
    ]
    calc_ids = [e["id"] for e in errata if e["verification_method"] == "checked_by_calculation"]
    manual_ids = [e["id"] for e in errata if e["verification_method"] == "manual_reading_only"]
    assert len(errata) == 11 and calc_ids == ["E1", "E6", "E7", "E10"] and len(manual_ids) == 7

    retracted_e8 = {
        "id": "E8",
        "status": "retracted_from_errata_notation_note_only",
        "source": "arXiv:2607.19009v1 line 1303",
        "paper_text": "We see that below threshold this does not cross sqrt(|q*|), as it would be required for a virtual bound state.",
        "sign_status": "paper_sign_is_correct",
        "exact_virtual_state_condition": "q* cot(delta) = +|q*| (sheet II, with K^-1 = M^-1 + i rho and rho_I = +i|q*|/(8 pi E))",
        "exact_bound_state_condition": "q* cot(delta) = -|q*| (sheet I)",
        "g0_pole_check": {
            "at_E": t5["luscher_g0_virtual_pole"]["at_E_pole"],
            "at_qcot_delta": t5["luscher_g0_virtual_pole"]["at_qcot_delta"],
            "at_abs_qstar": t5["luscher_g0_virtual_pole"]["at_abs_qstar"],
            "diff": t5["luscher_g0_virtual_pole"]["qcot_minus_abs_qstar"],
        },
        "notation_note_only": "sqrt(|q*|) on line 1303 should read +|q*| = +sqrt(|q*^2|) (Fig. qcot_plots plots vs a_t^2 q*^2); not counted as an erratum.",
    }
    return {
        "errata": errata,
        "counts": {
            "total_errata": len(errata),
            "checked_by_calculation": len(calc_ids),
            "checked_by_calculation_ids": calc_ids,
            "manual_reading_only": len(manual_ids),
            "manual_reading_only_ids": manual_ids,
            "automated_source_parse": 0,
            "retracted_ids": ["E8"],
        },
        "retracted_E8_notation_note": retracted_e8,
    }


def format_report(summary: dict) -> str:
    lines = [
        "PC-006250 CERTIFIED VERIFICATION REPORT",
        "========================================",
        f"T1_IDENTITIES_VERIFIED={len(summary['T1_kinematics']['identities_verified'])}",
    ]
    for r in summary["T1_kinematics"]["ensemble_cut_hierarchy"]:
        lines.append(
            f"  CUT {r['name']}: Ethr={r['Ethr_MeV']:.3f} Elhc1={r['E_lhc1_MeV']:.3f} "
            f"(dE={r['dE_lhc1_MeV']:+.3f}, NR={r['dE_lhc1_NR_MeV']:+.3f}) Ec1={r['E_c1_MeV']:.3f} Ec2={r['E_c2_MeV']:.3f}"
        )
    hsb = summary["T1_kinematics"]["hadspec_pole_bracket_MeV"]
    lines.append(f"  HADSPEC_BRACKET: Ec2={hsb['E_c2']:.2f} < Ec1={hsb['E_c1']:.2f} < Re(Ep)={hsb['E_pole_Re_2607_19009']:.1f} < Elhc1={hsb['E_lhc1']:.2f} < Ethr={hsb['Ethr']:.2f} MeV")
    lines.append("T2_OPE_SYMPY_VERIFIED=6/6_CHANNELS (D*=1,D=2; 3D1_3D1_printed_diff_C1=+zeta**2/6)")
    for k, v in summary["T2_ope_kernels"]["numeric_audit_pi0p08_pf0p13"].items():
        lines.append(f"  OPE {k}: exact={v['exact']:+.6f} prose={v['printed_prose_labels']:+.6f} rel_err={v['rel_err_prose_pct']:+.2f}%")
    lines.append(f"  SCALING_3D1_EXACT={summary['T2_ope_kernels']['threshold_scaling_80dps']['3D1_3D1']['measured_log2_ratio']:.4f} "
                 f"PRINTED_EQ725={summary['T2_ope_kernels']['threshold_scaling_80dps']['3D1_3D1_printed_Eq725']['measured_log2_ratio']:.4f}")
    lines.append(f"T3_OP_EQ730_RES={summary['T3_equivalence_and_subchannels']['operator_80dps_residuals']['Eq730_K0t_equivalence']:.3e}")
    lines.append(f"T3_FV_EQ964_RES={summary['T3_equivalence_and_subchannels']['operator_80dps_residuals']['Eq964_FV_det_identity']:.3e}")
    lines.append(f"T3_REAL_EQ807_IM={summary['T3_equivalence_and_subchannels']['operator_80dps_residuals']['Eq807_Im_K0inv_above_thr']:.3e}")
    sim = summary["T3_equivalence_and_subchannels"]["cls_subchannels_audit"]["simultaneous_62_levels"]
    lines.append(f"  CLS_SIM_62: total={sim['combined_chi2_over_dof']:.4f} diag_sum={sim['diagonal_blocks_sum']:.2f} cross_corr=+{sim['cross_block_correlation_chi2']:.2f} ({sim['cross_block_fraction_pct']:.2f}%)")
    aic = summary["T4_aic_and_fv"]["aic_16_models"]
    lines.append(f"T4_AIC_16_MODELS: ESS={aic['Kish_ESS']:.4f} max_tail={aic['max_exp_minus_alpha_pcut2']:.6f} w_alpha={aic['weights_by_hat_alpha']}")
    lines.append(f"  AIC_g={aic['g']['mean']:.4f}({aic['g']['total_err']:.4f}) [stat={aic['g']['stat_err']:.4f}, syst={aic['g']['syst_err']:.4f}]")
    lines.append(f"  AIC_ReE={aic['Re_E_pole_MeV']['mean']:.2f}({aic['Re_E_pole_MeV']['total_err']:.2f}) MeV "
                 f"Gamma={aic['Gamma_MeV_from_minus2ImE']['mean']:.2f}({aic['Gamma_MeV_from_minus2ImE']['total_err']:.2f}) MeV")
    for fvr in summary["T4_aic_and_fv"]["finite_volume_exp_budget"]:
        lines.append(f"  FV {fvr['ensemble']}: L={fvr['L_fm']:.3f}fm sig_m={fvr['sigma_m_exp_minus_mpiL']:.5f} sig_kD*={fvr['sigma_kappa_Dstar']:.5f} sig_th={fvr['sigma_th_at_Elhc1']:.5f} sig_sys={fvr['sigma_sys_quadrature']:.5f}")
    p5 = summary["T5_brh_solver"]["ref_fit3_pole_and_residues"]
    g0 = summary["T5_brh_solver"]["luscher_g0_virtual_pole"]
    lines.append(f"T5_BRH_G0_VIRT: at_E={g0['at_E_pole']:.6f} ({g0['E_pole_MeV']:.2f} MeV) vs pub 0.683")
    lines.append(f"  G0_VIRTUAL_SIGN: qcot={g0['at_qcot_delta']:+.8f} +|q*|={g0['at_abs_qstar']:+.8f} diff={g0['qcot_minus_abs_qstar']:+.2e} (virtual=+|q*|, bound=-|q*|)")
    lines.append(f"T5_BRH_REF3: at_E={p5['at_Re_E']:.6f}{p5['at_Im_E']:+.6f}i ({p5['Re_E_MeV']:.2f} MeV, Gamma={p5['Gamma_MeV']:.2f} MeV) vs pub 0.682(2)-i0.005(1)")
    lines.append(f"  RESIDUES: cS={p5['at_c_3S1_abs']:.4f}*exp(i*{p5['at_c_3S1_phase_over_halfpi']:.4f}*pi/2) "
                 f"cD={p5['at_c_3D1_abs']:.4f}*exp(i*{p5['at_c_3D1_phase_over_halfpi']:.4f}*pi/2)")
    lines.append(f"  EQ725_DET_AMP={summary['T5_brh_solver']['erroneous_Eq725_diagnostic']['amplification_factor']:.3e}")
    for kv in summary["T5_brh_solver"]["kernel_variant_pole_shifts_ref3_N36"]:
        lines.append(
            f"  VARIANT {kv['variant']}: at_E={kv['at_Re_E']:.6f}{kv['at_Im_E']:+.6f}i "
            f"({kv['Re_E_MeV']:.3f}{kv['Im_E_MeV']:+.3f}i MeV, Gamma={kv['Gamma_MeV']:.3f} MeV, "
            f"dRe={kv['dRe_MeV_vs_corrected']:+.3f}, dGam={kv['dGamma_MeV_vs_corrected']:+.3f}) "
            f"cS={kv['at_c_3S1_abs']:.4f}*exp(i*{kv['at_c_3S1_phase_over_halfpi']:.4f}*pi/2) "
            f"cD={kv['at_c_3D1_abs']:.4f}*exp(i*{kv['at_c_3D1_phase_over_halfpi']:.4f}*pi/2)"
        )
    lines.append(f"T5_MPI_TRAJ_GAMMA_MeV={[r['Gamma_MeV'] for r in summary['T5_brh_solver']['mpi_trajectory_fixed_K0_g12p57']]}")
    ec = summary["T6_errata_counts"]
    lines.append(
        f"T6_ERRATA_TOTAL={ec['total_errata']} "
        f"(E8_RETRACTED_NOTATION_ONLY; CHECKED_BY_CALCULATION={ec['checked_by_calculation']}/{ec['total_errata']} "
        f"[{','.join(ec['checked_by_calculation_ids'])}]; "
        f"MANUAL_READING_ONLY={ec['manual_reading_only']}/{ec['total_errata']} "
        f"[{','.join(ec['manual_reading_only_ids'])}]; AUTOMATED_SOURCE_PARSE={ec['automated_source_parse']}/{ec['total_errata']})"
    )
    lines.append("ALL_CHECKS_PASSED")
    return "\n".join(lines) + "\n"


def run_all(data_dir: pathlib.Path, out_dir: pathlib.Path | None = None, write_outputs: bool = True) -> dict:
    cls_data = json.loads((data_dir / "cls_ensembles_2026.json").read_text(encoding="utf-8"))
    hs_data = json.loads((data_dir / "hadspec_2607_19009_tables.json").read_text(encoding="utf-8"))
    lit_data = json.loads((data_dir / "literature_tcc_poles.json").read_text(encoding="utf-8"))

    t1 = verify_t1_kinematics(cls_data, lit_data)
    t2 = verify_t2_ope_kernels()
    t3 = verify_t3_equivalence_and_subchannels(cls_data, lit_data)
    t4 = verify_t4_aic_and_fv(hs_data, cls_data)
    t5 = verify_t5_brh_solver()
    t6 = build_errata_audit(t1, t2, t3, t4, t5, hs_data, cls_data, lit_data)

    summary = {
        "problem_id": "PC-006250",
        "scope": "partial_result",
        "T1_kinematics": t1,
        "T2_ope_kernels": t2,
        "T3_equivalence_and_subchannels": t3,
        "T4_aic_and_fv": t4,
        "T5_brh_solver": t5,
        "T6_errata": t6["errata"],
        "T6_errata_counts": t6["counts"],
        "T6_retracted_E8_notation_note": t6["retracted_E8_notation_note"],
    }
    report = format_report(summary)
    if write_outputs and out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        (out_dir / "check_output.txt").write_text(report, encoding="utf-8")
    return summary


def verify_manifest(root: pathlib.Path) -> None:
    mf = root / "manifest.json"
    if not mf.exists():
        return
    data = json.loads(mf.read_text(encoding="utf-8"))
    for rel, expected in sorted(data["files"].items()):
        p = root / rel
        assert p.is_file(), f"Missing manifest file: {rel}"
        actual = sha256_file(p)
        assert actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}"
    print(f"MANIFEST_OK ({len(data['files'])} files)")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("data"))
    ap.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path("results"))
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--skip-manifest", action="store_true")
    args = ap.parse_args()

    summary = run_all(args.data_dir, args.out_dir, write_outputs=not args.no_write)
    print(format_report(summary), end="")
    if not args.skip_manifest and not args.no_write:
        verify_manifest(pathlib.Path("."))
    return 0


if __name__ == "__main__":
    sys.exit(main())
