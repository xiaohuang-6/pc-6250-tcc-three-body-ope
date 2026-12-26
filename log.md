# Research and Verification Log (`PC-006250`)

Chronological record of real research steps, failed attempts, caught bugs, and final certified checks.

1. **Preflight & deduplication:** Read `PC-006250` statement (`status: partially_resolved`, checked 2026-12-01). Queried `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-6250`, `PC-006250`, `tetraquark`, `Tcc`, `one-pion`, and `three-body` in titles/bodies; confirmed zero prior `PC-6250` submissions.
2. **Primary-literature retrieval (minor initial errors resolved):**
   - Initial `export.arxiv.org` API queries returned HTTP 400 due to unencoded quotes; fixed via `urllib.parse.quote`. One 10th consecutive query returned HTTP 429; switched to direct polite e-print downloads (`1.2 s` pacing) for 20 core/companion arXiv papers (`2602.17204`, `2607.19009`, `2609.02840`, `2401.06609`, `2409.17059`, `2505.05466`, `2311.18793`, `2202.10110`, `2402.14715`, `2312.01930`, `2303.09441`, `2405.15741`, `2502.19375`, `2504.03473`, `2302.04505`, `2407.04649`, `2503.23944`, `2510.26459`, `2611.37496`, `2612.13926`) into private workspace only (not redistributed).
   - Downloaded `RUB_seminar_Nov26.pdf` (HTTP 200, 11.5 MB). `pdftotext` and `pypdf` were absent; extracted text via `/usr/bin/gs -sDEVICE=txtwrite` and stripped NUL bytes/excess whitespace in Python to read slides 1–38 cleanly.
3. **Key physics discoveries during primary-source reading:**
   - Caught `arXiv:2602.17204v1` line 244 (`5.58/5 = 1.17` vs. `1.116`), line 271 (`g M_D = 0.542(96)` dimensional typo), and line 291 (`K_3^{iso,0}` vs. Eq. (3) `K_3^{iso,1}`).
   - Caught `arXiv:2607.19009v1` line 234 (`27.98` vs. `27.88`), Eq. (309) vs. line 317 (`Gamma = 55` vs. `54`), line 1303 (`+sqrt(|q*|)` vs. `-|q*|`), duplicate author ORCID, mismatched `\left[..\right)` in $C_2({}^3P_2)$, and missing `=` in `\hat\alpha 170`.
   - While verifying `arXiv:2607.19009v1` Eqs. (713)–(779) numerically against direct canonical-basis angular integration, found `3P1` matched `1.000000000000` while `SS`, `SD`, `3P0`, `3P2` differed by 11–25% and `DD` by ~9x. Testing the $D\leftrightarrow D^\star$ particle-label swap (`D*=1, D=2`) brought 5/6 channels to `1.000000000000`, revealing **E6** (reversed prose labels on line 693).
   - Symbolic SymPy derivation of the remaining `DD` discrepancy immediately isolated exact `diff_C1 / g^2 = +zeta**2 / 6`, `diff_C2 = 0`, revealing **E7** (`-\zeta(2f+\zeta)` instead of `-\zeta(2f+3\zeta)` in Eq. (725), turning $O(p^{+4})$ barrier scaling into $O(p^{-4})$ divergence).
   - Caught `arXiv:2409.17059v3` line 992 digit transposition (`1.0663`, `2.0663` vs. `1.063311`, `2.063311`, $+5.76\ \mathrm{MeV}$) and line 1093 (`q_b^{2(\ell'+\ell)}` and `\cot\delta_{J=0}`), plus `2202.10110v4` (`-7.1` vs. `-7.2`) and `2405.15741v2` (`45 keV` virtual-state conflation).
   - Extracted `RUB_seminar_Nov26.pdf` slide 28 showing 62-level simultaneous $\chi^2 = 88.51$ exceeds diagonal block sum `65.14` by `+23.37` (`26.40%` cross-block correlation).
4. **Bugs caught and fixed in our verification code (`scripts/verify_all.py`):**
   - Prototype SymPy `proj_Q0` raised `GeneratorsError` without explicit generator `x`; fixed.
   - Prototype `verify_all.py` replaced `st**4` before `st**2` under `positive=True`, generating `Abs(x**2 - 1)`; fixed by substituting `st**2 -> 1 - x**2` first.
   - Prototype `T3` Eq. (807) unitarity test used `P_d + i*rho*u*u^T` yielding `Im(K0inv) = +2*rho = +0.274`; fixed propagator sign to physical `P_d - i*rho*u*u^T`, dropping residual to `2.477e-80`.
   - Prototype `T4` SymPy `integrate` returned `1 - erf` rather than `erfc`; replaced with exact Fundamental Theorem of Calculus derivative + infinity-limit proof.
   - Prototype `T2` circular-cut quadratic test had wrong sign `+2 q k x` instead of `-2 q k x`; corrected after confirming `arXiv:2607.19009v1` Eqs. (1380)–(1394) are exact.
   - Prototype `T2` threshold check assumed `3S1->3S1` scaled as $O(1)$; 80-dps measurement confirmed exact $O(p^2)$ scaling from the $p$-wave $DD^\star\pi$ vertex.
   - First Slurm run hit `assert abs(det_bad_test) > 0.1` with actual `|det_bad_test| = 2.051e-3` ($4.000\times 10^3\times$ amplification over corrected pole residual `5.128e-7`); updated threshold to `1e-4`.
   - Normalized cosmetic `-0.0` and `np.float64(...)` formatting in `summary.json` and `check_output.txt`.
5. **Final Slurm verification & remote clean-clone replay:** Executed double-run `./verify.sh` on a single-core CPU compute node and fresh remote clean-clone replay confirming byte-identical `results/summary.json` and `results/check_output.txt`, `TAMPER_TESTS_REJECTED=16/16`, `PYC_COUNT=0`, and `LEAK_HITS=0`.
