# PC-006250: Literature Audit, Two-Body BRH Reproduction ($m_\pi \approx 391\ \mathrm{MeV}$), and Spin-1 OPE Kernel Corrections

**Scope:** **Partial result** — literature audit, algebraic verification, and reproduction of published two-body relativistic BRH results (`arXiv:2607.19009v1`, $m_\pi \approx 391\ \mathrm{MeV}$) related to [PC-6250](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6250). There is **no fit to the CLS `X252`/`X253` spectra**, **no three-body $T_{cc}^+$ pole extraction**, and **no $\mathcal{K}_{\mathrm{df},3}$ constraint** because raw CLS `X252`/`X253` correlators, energy tables, and covariance matrices are not publicly released as of 2026-12-26; none are fabricated here.

## Highlights

- **Exact relativistic cut hierarchy (`T1`, SymPy + 80-dps Arb):** Reproduces published bounds and evaluates $E_{\mathrm{lhc}}^2 = 2(m_1^2+m_2^2) - m_{\mathrm{ex}}^2$, moving-cut pinch points $E_{c,1}, E_{c,2}$, and $I=1$ $DD$ decoupling thresholds across CLS `X252`/`X253`, `U101`/`H105`, Collins Sets 1–5, HadSpec ($m_\pi=391\ \mathrm{MeV}$), HAL QCD ($m_\pi=146.4\ \mathrm{MeV}$), and physical isospin-averaged masses.
- **New algebraic/labeling corrections to all 12 relativistic spin-1 OPE coefficients (`T2`, `arXiv:2607.19009v1` Appendix A.3):** SymPy derivation identifies two printed errata strictly at the algebraic/typographical level (`E6`: reversed $D/D^\star$ labels at line 693, producing $+13.2\%$ to $+25.0\%$ off-shell errors at $(p_i, p_f)=(0.08, 0.13)\,a_t^{-1}$; `E7`: $-\zeta(2f+\zeta)$ instead of $-\zeta(2f+3\zeta)$ in Eq. (725), exact difference $+g^2\zeta^2/6$, converting $O(p_i^2 p_f^2)$ threshold vanishing into an $O(p_i^{-2} p_f^{-2})$ divergence). Re-solving the two-body ref `#3` pole shows that the printed variants shift $\operatorname{Re} E$ by only $+0.081$ to $+3.560\ \mathrm{MeV}$ (all within $0.51\sigma$ on five of six observables and $2\sigma$ on $|c_D|$, already $+1.33\sigma$ corrected), so pole/residue reproduction does **not** identify which formulas the authors' internal code used.
- **80-dps equivalence verification & CLS subchannel audit (`T3`):** Re-verifies `arXiv:2609.02840v1` Eqs. (447), (626), (730), (807), and (964) to $\le 5.43\times 10^{-82}$, `arXiv:2409.17059v3` Appendix D, and `arXiv:2505.05466v2` matching constants; computes the `RUB_seminar_Nov26.pdf` slide 28 62-level simultaneous $\chi^2$ cross-block correlation ($+23.37$, or $26.40\%$ of total $\chi^2 = 88.51$) and the two virtual $D_0^*$ poles from the published `Dpi` ERE2 fit.
- **16-model AIC variance decomposition & FV exponential-suppression proxies (`T4`):** Reproduces `arXiv:2607.19009v1` Table III AIC averages and adds explicit statistical vs. systematic variance shares ($71.81\%$ systematic in $g$, $76.41\%$ in $\operatorname{Re} E_{\mathrm{pole}}$), Kish $\mathrm{ESS}=10.9269$, Gaussian tail bounds ($\max e^{-\alpha p_{\mathrm{cut}}^2} = 0.017510 \le 0.02$), and `arXiv:2609.02840v1` $\sigma_{\mathrm{sys}}$ proxies for `X252` ($0.0947$), `X253` ($0.0697$), `U101` ($0.1191$), `H105` ($0.0493$), and HadSpec $L/a_s \in \{16,20,24\}$.
- **Independent two-body coupled-channel ${}^3S_1$–${}^3D_1$ BRH reproduction at $m_\pi \approx 391\ \mathrm{MeV}$ (`T5`):** Reproduces `arXiv:2607.19009v1`'s Lüscher $g=0$ virtual state ($0.683505\,a_t^{-1}$ vs. $0.683$, confirming the virtual-state sign $a_t q^\star\cot\delta = +0.037494 = +a_t|q^\star|$ under $\mathcal{K}^{-1}=\mathcal{M}^{-1}+i\rho$), reference fit `#3` complex pole ($0.681964 - i\,0.004487\,a_t^{-1}$ vs. $0.682(2) - i\,0.005(1)$) and factorized residues ($c({}^3S_1)=1.6684\,e^{i\,1.0011\pi/2}$, $c({}^3D_1)=0.3632\,e^{-i\,1.0268\pi/2}$), reports the 4-variant kernel comparison (printed Eq. (725): $+0.081\ \mathrm{MeV}$, $\Delta\Gamma=+0.223\ \mathrm{MeV}$; printed labels: $+3.450\ \mathrm{MeV}$, $\Delta\Gamma=+0.605\ \mathrm{MeV}$; both: $+3.560\ \mathrm{MeV}$, $\Delta\Gamma=+0.808\ \mathrm{MeV}$), plus elastic unitarity, $S$-wave-only ablation, $g$-ramp, and $m_\pi$-trajectory ($\Gamma: 50.79 \to 27.05\ \mathrm{MeV}$ from $391 \to 280\ \mathrm{MeV}$).
- **11 primary-literature errata (`T6`, `E1`–`E7`, `E9`–`E12`; `E8` retracted):** `4/11` `checked_by_calculation` (`E1`, `E6`, `E7`, `E10`) and `7/11` `manual_reading_only` (`E2`, `E3`, `E4`, `E5`, `E9`, `E11`, `E12`); `0/11` automatically parsed from source files. `E8` is removed from the errata count (the paper's positive sign for virtual states is correct; only $\sqrt{|q^\star|}$ vs. $+|q^\star|$ remains as a notation note). See [proof.md](proof.md).

## Relevance to `X252`/`X253`

None of the items above fits `X252`/`X253`, constrains $\mathcal{K}_{\mathrm{df},3}$, or extracts a three-body pole; `E6` and `E7` belong to the two-body spin-1 OPE expressions in `arXiv:2607.19009v1` Appendix A.3, not the three-body RFT QC3 kernel of `arXiv:2401.06609` / `2409.17059` / `2602.17204`. Their value for `X252`/`X253` is as pre-release checks: preventing off-shell mislabeling and a $p^{-4}$ ${}^3D_1$ divergence if `X252`/`X253` (where $D^\star$ remains stable) is cross-checked against the two-body BRH equations, quantifying the cut/FV/cross-block scales (`X252`/`X253` $\sigma_\kappa(D^\star), \sigma_{\mathrm{th}} \approx 2\sigma_m$; cross-block $\chi^2 = +23.37$), and illustrating why fit-model/cutoff systematics dominate the HadSpec two-body AIC error budget.

## Repository Layout

- `proof.md` — Complete derivations, certified tables, errata catalog, and references.
- `log.md` — Chronological research, debugging, and verification log.
- `scripts/verify_all.py` — Deterministic SymPy + 80-dps Arb/`mpmath` + BRH solver verification suite.
- `scripts/tamper_suite.py` — 16 independent negative/tamper tests (`TAMPER_TESTS_REJECTED=16/16`).
- `data/*.json` — Transcribed published parameters and summary tables (no arXiv `.tex` tarballs or figures redistributed).
- `results/summary.json`, `results/check_output.txt` — Certified deterministic outputs verified byte-identical across double-run and fresh remote clean-clone replay.
- `trace/events.jsonl` — Sanitized research-tool trajectory.
- `manifest.json` — SHA-256 hashes and byte sizes of all tracked deliverables.
- `verify.sh` — Single-command end-to-end verification (`verify_all.py`, `tamper_suite.py`, `PYC_COUNT=0`, `LEAK_HITS=0`).

## Reproducing

```bash
./verify.sh
```

Requires Python 3.13+ with `sympy`, `mpmath`, `python-flint`, and `numpy`.

## Licensing & Attribution

- **Code** (`scripts/`, `verify.sh`): Apache License 2.0.
- **Prose and derived numerical tables** (`proof.md`, `README.md`, `log.md`, `results/`, `data/`): CC BY 4.0.
- **Author:** Xiao Huang, Duke University (`https://orcid.org/0000-0002-8680-7029`).
