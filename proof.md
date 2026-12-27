# Literature Audit, Two-Body BRH Reproduction ($m_\pi \approx 391\ \mathrm{MeV}$), Relativistic Spin-1 OPE Kernel Corrections, and Primary-Literature Errata for $T_{cc}^+$ Lattice QCD (`PC-006250`)

**Author:** Xiao Huang (Duke University, ORCID `https://orcid.org/0000-0002-8680-7029`)
**Status:** Partial result — reproduction and primary-literature audit (no fit to CLS `X252`/`X253` spectra, no three-body pole extraction, no $\mathcal{K}_{\mathrm{df},3}$ constraint)
**Verification:** `SymPy 1.14.0`, 80-digit `python-flint` Arb / `mpmath`, independent two-body coupled-channel ${}^3S_1$–${}^3D_1$ relativistic BRH integral-equation solver on published HadSpec ($m_\pi \approx 391\ \mathrm{MeV}$) parameters, double-run byte-identical replay via `./verify.sh` (`TAMPER_TESTS_REJECTED=16/16`, `PYC_COUNT=0`, `LEAK_HITS=0`).

---

## 0. Honest Scope Statement: What Is Reproduced, What Is New, and Relevance to `X252`/`X253`

The open target of `PC-006250` asks for controlled statistical and fit-model uncertainties on the complex-conjugate $T_{cc}^+$ poles extracted from the CLS `X252` ($L/a=36$, $M_\pi L \approx 3.4$) and `X253` ($L/a=40$, $M_\pi L \approx 3.7$) ensembles at $M_\pi \approx 280\ \mathrm{MeV}$ and $a \approx 0.064\ \mathrm{fm}$ using a three-body relativistic field-theoretic (RFT) quantization condition (QC3). As of 2026-12-26, the raw `X252`/`X253` correlators, finite-volume energy tables, and full covariance matrices have not been publicly released (`RUB_seminar_Nov26.pdf`, slides 32 and 35).

Consequently, this work is strictly a **reproduction and primary-literature audit (partial result)**:
- There is **no fit to the CLS `X252`/`X253` spectra**, **no three-body $T_{cc}^+$ pole extraction**, and **no $\mathcal{K}_{\mathrm{df},3}$ constraint**.
- No synthetic finite-volume energies or covariance matrices are fabricated.
- The pole, residue, unitarity, coupling-ramp, and $m_\pi$-trajectory calculations (Section 5) reproduce and probe the published **two-body** relativistic BRH analysis of Lachini & Briceño (`arXiv:2607.19009v1`) on HadSpec data at $m_\pi \approx 391\ \mathrm{MeV}$ (where $D^\star$ is stable).

| Category | Items delivered in this repository |
|---|---|
| **Reproduction of published work** | Cut-hierarchy formulas (`T1`) checked against `2609.02840v1`, `2607.19009v1`, `2504.03473v2`, `2402.14715v3`, and `2409.17059v3`; 80-dps verification of published algebraic identities (`T3`: `2609.02840v1` Eqs. (447), (626), (730), (807), (964), `2409.17059v3` App. D, `2505.05466v2` matching constants); `2607.19009v1` Table III 16-model AIC re-aggregation (`T4`); independent two-body BRH solver reproduction of `2607.19009v1`'s HadSpec ($m_\pi \approx 391\ \mathrm{MeV}$) $g=0$ virtual state, ref `#3` complex pole and residues, elastic unitarity, $g$-ramp, and $m_\pi$-trajectory (`T5`). |
| **New audit findings & derived diagnostics** | Two exact algebraic/labeling corrections (`E6`, `E7`) to the printed spin-1 OPE partial-wave expressions in `arXiv:2607.19009v1` Appendix A.3 plus a 4-variant pole/residue sensitivity check (showing ref `#3` shifts by only $0.081$–$3.560\ \mathrm{MeV}$); nine additional cataloged primary-literature errata (`E1`–`E5`, `E9`–`E12`, giving **11 errata total** after retracting `E8`: 4/11 `checked_by_calculation` and 7/11 `manual_reading_only`) with exact line locators; explicit statistical vs. systematic variance shares (`71.81%` in $g$, `76.41%` in $\operatorname{Re} E_{\mathrm{pole}}$) and Kish $\mathrm{ESS}=10.9269$ from Table III; CLS `X252`/`X253` cut-hierarchy numbers and FV exponential-suppression proxies ($\sigma_m, \sigma_\kappa(D^\star), \sigma_{\mathrm{th}}, \sigma_{\mathrm{sys}}$); the `RUB_seminar_Nov26.pdf` slide 28 62-level simultaneous $\chi^2$ block-sum difference ($+23.37$, or $26.40\%$); the two virtual $D_0^*$ poles implied by the published `Dpi` ERE2 fit; and the two-body $S$-wave-only ablation. |

**How, if at all, do these help the CLS `X252`/`X253` extraction?** They do **not** supply missing `X252`/`X253` data or constrain $\mathcal{K}_{\mathrm{df},3}$. In particular, errata **E6** and **E7** affect the **two-body** partial-wave spin-1 OPE expressions printed in `arXiv:2607.19009v1` Appendix A.3, **not** the three-body RFT QC3 exchange kernel $\mathcal{G}$ of `arXiv:2401.06609` / `2409.17059` / `2602.17204`. Their practical relevance is limited to pre-release checks and cross-method comparisons: (i) if a future `X252`/`X253` analysis (where $D^\star$ remains stable, $M_{D^*}-M_D \approx 134\text{--}136\ \mathrm{MeV} < M_\pi = 280\ \mathrm{MeV}$) cross-checks against the two-body BRH equations using printed Appendix A.3 expressions, **E6** and **E7** prevent $+13\text{--}25\%$ off-shell channel mislabeling and an unphysical $O(p_i^{-2}p_f^{-2})$ ${}^3D_1$ threshold divergence (even though at the $391\ \mathrm{MeV}$ ref `#3` pole itself the shifts are only $0.081$–$3.560\ \mathrm{MeV}$); (ii) the `X252`/`X253` cut hierarchy, FV proxy table ($\sigma_\kappa(D^\star), \sigma_{\mathrm{th}} \approx 2\sigma_m$), and `RUB_seminar_Nov26.pdf` cross-block $\chi^2$ audit record reference scales to verify once raw spectra and covariances are released; and (iii) the HadSpec 16-model AIC variance decomposition motivates propagating fit-model and regulator systematics alongside statistical errors.

---

## 1. Theorem T1: Exact Relativistic Cut Hierarchy and Moving-Cut Analyticity Bounds

For elastic scattering $1(m_1) + 2(m_2) \to 1(m_1) + 2(m_2)$ exchanging a particle of mass $m_{\mathrm{ex}}$ in the $u$-channel, the CMF energies satisfy $\omega_2^2 - \omega_1^2 = m_2^2 - m_1^2$ and $q^{\star 2} = (s - (m_1+m_2)^2)(s - (m_1-m_2)^2)/(4s)$. At forward exchange kinematics ($x = \cos\theta = +1$),
$$
u(x=+1) = (\omega_2 - \omega_1)^2 - 4 q^{\star 2} = \frac{(m_2^2 - m_1^2)^2}{s} - 4 q^{\star 2} = 2(m_1^2 + m_2^2) - s.
$$
Setting $u(x=+1) = m_{\mathrm{ex}}^2$ yields the exact relativistic left-hand branch point and scattering momentum squared:
$$
E_{\mathrm{lhc}}^2 = 2(m_1^2 + m_2^2) - m_{\mathrm{ex}}^2, \qquad
q_{\mathrm{lhc}}^2 = \frac{(m_2^2 - m_1^2)^2 - m_{\mathrm{ex}}^2\big(2m_1^2 + 2m_2^2 - m_{\mathrm{ex}}^2\big)}{4\big(2m_1^2 + 2m_2^2 - m_{\mathrm{ex}}^2\big)}.
$$
SymPy verifies both identities identically, as well as the unequal-mass scalar special case $E_{\mathrm{lhc}}^2 = m^2 + 2M^2$ (`arXiv:2609.02840v1`, Eq. (210)) and the scalar circular-cut pinch energies $E_{\mathrm{circ}}^{(1)} = \frac{1}{2}(M + \sqrt{5M^2 - 4m^2})$ and $E_{\mathrm{circ}}^{(2)} = (M^2 - m^2)/m$ (`arXiv:2609.02840v1`, Eq. (297)).

For $DD^*$ scattering with one-pion exchange ($m_{\mathrm{ex}} = m_\pi$), the real-axis moving-cut pinch energies (`arXiv:2607.19009v1`, Eqs. (1439)–(1480)) satisfy $u_{1,2}(0, q^\star_{c}, x; s) = m_\pi^2$ with $A_\pi = m_D^2 + m_{D^*}^2 - m_\pi^2$:
$$
E_{c,1} = \frac{A_\pi}{2m_{D^*}} + \sqrt{m_{D^*}^2 + \left(\frac{A_\pi}{2m_{D^*}}\right)^2 - m_D^2}, \qquad
E_{c,2} = \sqrt{m_D^2 + \left(\frac{A_\pi}{2m_D}\right)^2 - m_{D^*}^2} + \frac{A_\pi}{2m_D}.
$$
In the $I=1$ $DD$ subchannel, the two-pion-exchange decoupling point (`arXiv:2409.17059v3`, Eq. (1000)) lies at $E/m_D = 2\sqrt{1-\kappa^2} + \kappa$ with $\kappa = m_\pi/m_D$.

### Table 1. Certified 80-dps Cut Hierarchy Across $T_{cc}^+$ Lattice Ensembles (MeV)

| Ensemble / Setup | $m_D$ | $m_{D^*}$ | $m_\pi$ | $E_{\mathrm{thr}}$ | $\Delta E_{\mathrm{lhc},1\pi}$ (rel.) | $\Delta E_{\mathrm{lhc},1\pi}$ (NR) | $E_{c,2}$ | $E_{c,1}$ | $E_{\mathrm{lhc},1\pi}$ | $q_0^{D\pi}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CLS `U101`/`H105` | 1927.0 | 2049.0 | 280.0 | 3976.000 | $-7.995$ | $-7.995$ | 3941.986 | 3945.931 | 3968.005 | 243.914 |
| CLS `X252`/`X253` ($r=1.07041$, $m_D=1927$) | 1927.0 | 2062.680 | 280.0 | 3989.680 | $-7.525$ | $-7.527$ | 3957.443 | 3961.559 | 3982.155 | 236.291 |
| CLS `X252`/`X253` ($r=1.07041$, $m_D=1903.4$) | 1903.4 | 2037.418 | 280.0 | 3940.818 | $-7.676$ | $-7.677$ | 3907.938 | 3912.136 | 3933.143 | 237.157 |
| HadSpec nominal ($m_\pi=391$) | 1886.0 | 2010.0 | 391.0 | 3896.000 | $-17.687$ | $-17.665$ | 3820.646 | 3829.735 | 3878.313 | 357.564 |
| HadSpec ($a_t m_\pi = 0.06906$) | 1886.0 | 2010.0 | 391.294 | 3896.000 | $-17.717$ | $-17.694$ | 3820.520 | 3829.624 | 3878.283 | 357.860 |
| HAL QCD ($m_\pi=146.4$) | 1874.0 | 2015.0 | 146.4 | 3889.000 | $-0.200$ | $-0.200$ | 3888.141 | 3888.257 | 3888.800 | 37.990 |
| Physical isospin-avg ($m_\pi=135.0$) | 1867.2 | 2008.6 | 135.0 | 3875.800 | $+0.228$ | $+0.229$ | 3876.783 | 3876.650 | 3876.028 | unbound |

For HadSpec ($a_t^{-1} = 5666\ \mathrm{MeV}$), the certified ordering brackets the AIC-averaged pole (`arXiv:2607.19009v1`, Eq. (309)) strictly inside the straight-contour analyticity window:
$$
E_{c,2} = 3820.65\ \mathrm{MeV} < E_{c,1} = 3829.74\ \mathrm{MeV} < \operatorname{Re}(E_{\mathrm{pole}}) = 3854.0\ \mathrm{MeV} < E_{\mathrm{lhc},1\pi} = 3878.31\ \mathrm{MeV} < E_{\mathrm{thr}} = 3896.00\ \mathrm{MeV},
$$
with $a_t E_{c,1} = 0.675915$ and $a_t E_{c,2} = 0.674311$ (matching the paper's $0.676$ and $0.674$). Notice the exact $1\pi$ LHC sits $24.31\ \mathrm{MeV}$ *above* $\operatorname{Re}(E_{\mathrm{pole}})$ and the two-pion LHC sits at $E_{\mathrm{lhc},2\pi} = 3818.73\ \mathrm{MeV}$ ($a_t E_{\mathrm{lhc},2\pi} = 0.673972$), just below $E_{c,2}$. All five charm-quark-mass sets of Collins et al. (`arXiv:2402.14715v3`, Table I) are verified identically; Set 5 prints $E_{\mathrm{th}} = 4.922\ \mathrm{GeV}$ vs. $2.415 + 2.506 = 4.921\ \mathrm{GeV}$ from unrounded rounding.

For CLS `U101`/`H105`, $q_{\mathrm{lhc},1\pi}^2/E_{\mathrm{thr}}^2 = -10.0351 \times 10^{-4}$ (matching `arXiv:2504.03473v2`'s $-10.03(8)\times 10^{-4}$) and $\Delta E_{\mathrm{lhc},1\pi} = -7.995\ \mathrm{MeV}$ (matching $-7.98(5)\ \mathrm{MeV}$). In `arXiv:2409.17059v3` line 1000, $2\sqrt{1-\kappa^2} + \kappa = 2.124078$ (matching `2.1241`), while line 992 misprints $m_{D^*}/m_D = 1.0663$ and $E_{DD^*}/m_D = 2.0663$ instead of $2049/1927 = 1.063311$ and $2.063311$ (Erratum **E10**, shift $+5.76\ \mathrm{MeV}$).

---

## 2. Theorem T2: Exact Partial-Wave Projection of Relativistic Spin-1 OPE Kernels and Two Algebraic/Labeling Errata in `arXiv:2607.19009v1`

We derive from first principles in SymPy the exact canonical-basis partial-wave projection of the symmetrized $u$-channel spin-1 OPE kernel (`arXiv:2607.19009v1`, Eqs. (477)–(529)):
$$
\mathcal{E}_{\mathbf{k}' m'_{s_2};\,\mathbf{k} m_{s_2}}(P) = -\frac{g^2}{2}\,\mathbb{L}_{m'_{s_2} m_{s_2}}(\mathbf{k}', \mathbf{P}-\mathbf{k}'; \mathbf{k}, \mathbf{P}-\mathbf{k}) \left(\frac{1}{u_1 - m_\pi^2} + \frac{1}{u_2 - m_\pi^2}\right),
$$
using exact active Lorentz boosts, canonical spin-1 polarization vectors $\varepsilon^\mu(\pm) = \frac{1}{\sqrt{2}}(0, \mp 1, -i, 0)$, $\varepsilon^\mu(0) = (0,0,0,1)$, exact Clebsch–Gordan couplings $\langle \ell m, 1 m_S | J m_J\rangle$, and exact Legendre projection $\frac{1}{2}\int_{-1}^{1} dx\, P(x)/(x-\zeta) = C_1 + C_2 Q_0(\zeta)$.

**Theorem T2 (Exact Symbolic Verification & Errata E6, E7).** Let incoming $D^\star, D$ be labeled $(1, 2)$ and outgoing $D^\star, D$ be labeled $(3, 4)$ (with $\gamma_j = \omega_j/m_j$, $\beta_j = |\mathbf{p}_j|/\omega_j$, $f_1 = \gamma_1(\beta_1/\beta_4 + \zeta)$, $f_3 = \gamma_3(\beta_3/\beta_2 + \zeta)$, $f = f_1 + f_3 - \zeta$, $f' = \gamma_1\gamma_3[\zeta(\beta_1/\beta_4 + \beta_3/\beta_2 + \zeta) + \beta_1\beta_3/(\beta_4\beta_2)]$). Then:
1. All six coefficient pairs $(C_1, C_2)$ for ${}^3S_1\to{}^3S_1$, ${}^3S_1\to{}^3D_1$, ${}^3P_0\to{}^3P_0$, ${}^3P_1\to{}^3P_1$, ${}^3P_2\to{}^3P_2$ match `arXiv:2607.19009v1` Eqs. (713)–(723) and (739)–(779) with **identically zero** symbolic difference (`diff_C1 = 0`, `diff_C2 = 0`).
2. The prose of `arXiv:2607.19009v1` line 693 reverses the particle labels as "incoming $D$ and $D^\star$ as particles 1 and 2, and the outgoing $D$ and $D^\star$ as particles 3 and 4" (**Erratum E6**). Applying those prose labels literally produces errors of $+13.15\%$ (`3S1->3S1`), $+13.41\%$ (`3S1->3D1`), $+25.02\%$ (`3P0`), and $-19.62\%$ (`3P2`) at $(p_i, p_f) = (0.08, 0.13)\,a_t^{-1}$ (HadSpec masses).
3. For ${}^3D_1\to{}^3D_1$, the printed Eq. (725) reads $C_1^{1^+} = -\frac{g^2}{12}[\frac{2}{3}(1+2\gamma_1)(1+2\gamma_3) - 4\gamma_1\gamma_3 - \zeta(2f+\zeta) - 4f']$, which differs from the exact SymPy derivation by **`diff_C1 / g^2 = +zeta^2 / 6`** (`diff_C2 = 0`, **Erratum E7**). The exact term is **`-zeta(2f + 3*zeta)`**, matching the `(2f + 3*zeta)` factor already printed in $C_2^{1^+}$ (Eq. (726)).
4. **Threshold scaling (80-dps Arb, halving $(p_i, p_f) \to (p_i/2, p_f/2)$):**

| Partial wave | Exact $\log_2$ slope | Expected | Printed Eq. (725) | Off-shell prose error at $(0.08, 0.13)\,a_t^{-1}$ |
|---|---:|---:|---:|---:|
| ${}^3S_1 \to {}^3S_1$ | $+1.999127$ | $+2$ (from $p$-wave vertex) | — | $+13.15\%$ |
| ${}^3S_1 \to {}^3D_1$ | $+1.999001$ | $+2$ | — | $+13.41\%$ |
| ${}^3D_1 \to {}^3D_1$ | $+3.998138$ | $+4$ | **$-3.998661$** | $+826.34\%$ |
| ${}^3P_0 \to {}^3P_0$ | $+1.998993$ | $+2$ | — | $+25.02\%$ |
| ${}^3P_1 \to {}^3P_1$ | $+1.999331$ | $+2$ | — | $0.00\%$ |
| ${}^3P_2 \to {}^3P_2$ | $+1.998825$ | $+2$ | — | $-19.62\%$ |

Thus, strictly at the algebraic level, implementing printed Eq. (725) verbatim destroys the $O(\zeta^2)$ cancellation between $C_1$ and $C_2 Q_0(\zeta)$, turning the required $O(p_i^2 p_f^2)$ $D$-wave barrier suppression into an $O(p_i^{-2} p_f^{-2})$ threshold divergence (scaling as $p^{-4}$ when $p_i, p_f \to 0$ jointly). However, as shown in Section 5 (Table 3), when the coupled-channel two-body BRH pole equation is re-solved at HadSpec reference fit `#3`, the printed Eq. (725), the printed particle labels, and both together still agree with the published pole and residues within $0.51\sigma$ on five of six observables and within $2\sigma$ on $|c_D|$ (already $+1.33\sigma$ corrected vs. $+1.54\sigma$ to $+1.91\sigma$ printed; mass shifts $+0.081$ to $+3.560\ \mathrm{MeV}$). Accordingly, **E6** and **E7** are restricted to what the algebra proves about the printed text in Appendix A.3; pole and residue reproduction does **not** establish which formulas were used in the authors' internal code.

In addition, SymPy verifies that the circular-cut momentum roots $k_{1,\pm}(q^\star, x)$ and $k_{2,\pm}(q^\star, x)$ (`arXiv:2607.19009v1`, Eqs. (1380)–(1408)) satisfy $(A_\pi - 2 q^\star k x)^2 = 4(m_{D,D^*}^2 + q^{\star 2})(m_{D^*,D}^2 + k^2)$ identically.

---

## 3. Theorem T3: BRH $\leftrightarrow$ RFT Equivalence, $D^\star$ Pole-Residue Matching, and CLS Subchannel Audits

1. **Scalar bound-state & operator equivalence (`arXiv:2609.02840v1`).** SymPy certifies Eq. (447) ($M^2 = 4m^2(1 - 1/(ma)^2)$ solves $\mathcal{M}_2^{-1}(M^2) = 0$, with residue $-\lambda^2 = -128\pi M/a$ for $ma > 1$) and Eq. (626) ($\lim_{p\to q} Z(p;E) = 2\omega(q)$). At 80 dps in `mpmath` on a deterministic $4\times 4$ symmetric test system:
   - Eq. (730) ($\mathcal{K}_0^{(t)} = [1 + (\mathcal{E}_S+\varepsilon)\delta_2]^{-1}[\varepsilon - (\mathcal{E}_S+\varepsilon)\delta_2 \mathcal{E}_S]$) reproduces $\mathcal{W}$ to residual $5.281 \times 10^{-82}$.
   - Eq. (964) finite-volume determinant identity ($\Delta - \Delta\mathcal{W}_L\Delta = [1 + \Delta(\mathcal{E}+\varepsilon)]^{-1}\Delta$) holds to residual $5.433 \times 10^{-82}$.
   - Eq. (807) elastic-unitarity reality above threshold holds with $|\operatorname{Im}\mathcal{K}_0^{-1}(E)| = 2.477 \times 10^{-80}$ (using the physical propagator sign $\operatorname{Im}\Delta_2 = -\rho$).

2. **$D^\star \to D\pi$ pole-residue matching (`arXiv:2409.17059v3`, Appendix D).** SymPy certifies Eq. (appD3) identically:
   $$
   r_1^{(1)} = -3|q_0| - \frac{128\pi}{g_{DD^*\pi}^2}\frac{m_{D^*}^5}{m_{D^*}^4 - (m_\pi^2 - m_D^2)^2} < -3|q_0|,
   $$
   with $g_{DD^*\pi}^2 = 4 g^2 m_D m_{D^*} / f_\pi^2$. At $m_D=1927$, $m_{D^*}=2049$, $m_\pi=280$, $f_\pi=130\ \mathrm{MeV}$ ($q_0/m_D = 0.126577$), 80-dps solution of the exact $p$-wave cubic $k^3 + \frac{1}{2}r_1^{(1)} k^2 + 1/a_1^{(1)} = 0$ ($q = ik$) yields:

| $g$ | $g_{DD^*\pi}$ | $\sqrt{3/2}\,g_{DD^*\pi}$ | $r_1^{(1)}/m_D$ | $a_1^{(1)} m_D^3$ | Virtual pole $k_v/m_D$ | Distant sheet-I pole $k_f/m_D$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.4996 | 15.272879 | 18.705380 | $-7.700005$ | 16.762853 | $-0.122544$ | $+3.845969$ |
| 0.5464 | 16.703565 | 20.457606 | $-6.499722$ | 19.983848 | $-0.121825$ | $+3.245109$ |
| 0.6094 | 18.629488 | 22.816370 | $-5.299756$ | 24.735550 | $-0.120794$ | $+2.644095$ |

   This confirms `arXiv:2409.17059v3` line 1040 ($r_1/m_D \in [-7.7, -5.3]$, $a_1 m_D^3 \in [16.8, 24.7]$, virtual companion $\approx -0.12\,i$, far sheet-I pole $\approx +3\,i$). For `arXiv:2607.19009v1` Eq. (352), $g_0 = 0.5$, $f_\pi = 130\ \mathrm{MeV}$ yields $\sqrt{3/2}\,g_{DD^*\pi} = 18.7204$ (at $m_\pi=280$) and $18.3430$ (at $m_\pi=391$); Lachini & Briceño's extracted $g = 11.8(7)$ corresponds to $g_0 \approx 0.3216$ if $f_\pi = 130\ \mathrm{MeV}$ is held fixed (larger $f_\pi$ at $m_\pi=391\ \mathrm{MeV}$ raises the implied $g_0$ proportionally).

3. **RFT–LS–BRH matching check (`arXiv:2505.05466v2`, Eqs. (1068)–(1100)).** We verify $|q_0|_{\mathrm{rel}}/m_D = 0.126577$ (vs. $0.1266$), HQET $|q_0|_{\mathrm{NR}}/m_D = \sqrt{m_\pi^2-\Delta^2}/m_D = 0.130786$ (vs. $0.1308$), $\zeta_{\mathrm{rel}}^2/m_D^2 = 2.235104$ (vs. $2.235$), $\zeta_{\mathrm{HQET}}^2/m_D^2 = 2.386207$ (vs. $2.386$), $c_0 m_D^2 = -11.7466$ (vs. $-11.75$), and $\mathcal{K}_0^{(0)} = 137.8832$ (vs. $137.9$).

4. **CLS `X252`/`X253` subchannel & 62-level simultaneous-fit audit (`arXiv:2602.17204v1`; `RUB_seminar_Nov26.pdf`).**
   - $I=1$ $DD$ (8 levels, `X252`, `arXiv:2602.17204v1` lines 241–244): $C_1 = -0.454(14)$ gives $a_{0,s} M_D = -1/C_1 = 2.2026(679)$ (reported `2.21(7)`), $r_{0,s} M_D = 2 C_2 = -3.92(1.54)$ (reported `-3.91(1.54)`), and $\chi^2/\mathrm{dof} = 5.58/5 = \mathbf{1.116000}$ (reported **`1.17`**, Erratum **E1**).
   - $I=1$ $DD$ (16 levels, `X252+X253`, `RUB_seminar_Nov26.pdf` slides 23–24): $C_1 = -0.437(12)$, $C_2 = -4.48(85)$, $C_3 = -14.2(9.8)$ gives $a_0 M_D = 2.2883$, $r_0 M_D = -8.96$, $\chi^2/\mathrm{dof} = 13.02/13 = 1.001538$.
   - $I=1/2$ $D\pi$ (32 levels + 1 Bayesian prior $g = 0.55(10)$, 4 parameters $\Rightarrow \mathrm{dof} = 32 + 1 - 4 = 29$): $\chi^2/\mathrm{dof} = 36.50/29 = 1.258621$ (`1.26`). Solving the $s$-wave modified ERE2 virtual-state condition $(r_{0,s}/2)(-\kappa^2 - q_{0,s}^2) + \kappa = 0$ yields two virtual $D_0^*$ poles at $k/M_D = -0.037077$ and $-0.215768$.
   - **62-level simultaneous fit (`RUB_seminar_Nov26.pdf`, slides 27–28):** `X252` alone gives $34.61/25 = 1.3844$, `X253` alone gives $38.64/25 = 1.5456$, and combined `X252+X253` gives $88.51/56 = 1.580536$. Summing the four diagonal $\chi^2$ blocks yields $16.30 + 7.14 + 19.07 + 22.63 = \mathbf{65.14}$, proving that **off-diagonal cross-block correlations contribute $+23.37$ ($26.40\%$) of the total $\chi^2$**.

---

## 4. Theorem T4: 16-Model AIC Re-Analysis (`arXiv:2607.19009v1`), Cutoff Tails, and Finite-Volume Exponential Budget

By the Fundamental Theorem of Calculus, SymPy verifies the exact Gaussian tail integrals $I_{SS}, I_{SD}, I_{DD}$ (`arXiv:2607.19009v1`, Eqs. (1048)–(1080)): $-\partial_{p_{\mathrm{cut}}} I = \text{integrand}$ and $\lim_{p_{\mathrm{cut}}\to\infty} I = 0$. All three regulator scales in Table I satisfy $\Lambda_\alpha = a_t^{-1}/\sqrt{\hat\alpha} \in \{0.434562, 0.540232, 0.801293\}\ \mathrm{GeV}$ (matching `{0.435, 0.540, 0.801}`).

Across all 16 models in Table III (`tab:pole_couplings`), $\mathrm{AIC} = \chi^2 + 2 N_{\mathrm{pars}}$ is strictly non-decreasing from $37.88$ to $42.20$, every row satisfies $\exp(-\hat\alpha\,a_t^2 p_{\mathrm{cut}}^2) \le 0.017510 < 0.02$ (minimum $0.002742$), the Kish effective sample size is $\mathrm{ESS} = 1/\sum w_i^2 = 10.9269$, and normalized weights by cutoff are $w(\hat\alpha=170) = 0.430913$, $w(\hat\alpha=110) = 0.399855$, $w(\hat\alpha=50) = 0.169233$. Applying the law of total variance ($\sigma_{\mathrm{tot}}^2 = \sum w_i \sigma_i^2 + \sum w_i(\mu_i - \bar\mu)^2$):

| Observable | Recomputed AIC avg (stat, syst; tot) | Syst. var. share | Published (`2607.19009`) |
|---|---|---:|---|
| $g$ | $11.7640\ (0.3851,\ 0.6147;\ \mathbf{0.7254})$ | $71.81\%$ | $11.8(7)$ |
| $\operatorname{Re}(E_{\mathrm{pole}})$ [MeV] | $3851.69\ (7.76,\ 13.96;\ \mathbf{15.97})$ | $76.41\%$ | $3854(15)$ |
| $\Gamma = -2\operatorname{Im}(E_{\mathrm{pole}})$ [MeV] | $56.12\ (9.63,\ 10.34;\ \mathbf{14.13})$ | $53.56\%$ | $55(14)$ (Eq. 309) / $54(14)$ (L317) |
| $|c({}^3S_1)|$ [GeV] | $10.55\ (1.14,\ 1.16;\ \mathbf{1.63})$ | $51.05\%$ | $11(2)$ |
| $\arg c({}^3S_1)/(\pi/2)$ | $0.978\ (0.029,\ 0.021;\ \mathbf{0.036})$ | $35.42\%$ | $0.98(3)$ |
| $|c({}^3D_1)|$ [GeV] | $1.803\ (0.198,\ 0.204;\ \mathbf{0.284})$ | $51.63\%$ | $1.8(3)$ |
| $\arg c({}^3D_1)/(\pi/2)$ | $-1.025\ (0.128,\ 0.126;\ \mathbf{0.180})$ | $49.35\%$ | $-1.0(2)$ |

Notably, **more than 70% of the total variance in both $g$ and $\operatorname{Re}(E_{\mathrm{pole}})$ is fit-model and $\hat\alpha$-cutoff systematic variance**, underscoring why `PC-006250` requires full propagation across admissible parametrizations and regulators.

### Table 2. Finite-Volume Exponential-Suppression Budget (`arXiv:2609.02840v1`, Eqs. (985)–(998))

Using $\hbar c = 197.3269804\ \mathrm{MeV\cdot fm}$, $\sigma_m = e^{-M_\pi L}$, $\sigma_\kappa = e^{-|q_0^{D\pi}| L}$, $\sigma_{\mathrm{th}} = e^{-2\kappa_{\mathrm{th}}(E_{\mathrm{lhc},1\pi}) L/\sqrt{3}}$, and $\sigma_{\mathrm{sys}} = \sqrt{\sigma_m^2 + \sigma_\kappa^2 + \sigma_{\mathrm{th}}^2}$:

| Ensemble | $L$ [fm] | $M_\pi L$ | $\sigma_m$ | $\sigma_\kappa(D^\star)$ | $\sigma_{\mathrm{th}}(E_{\mathrm{lhc},1\pi})$ | $\sigma_{\mathrm{sys}}$ | $\sigma_\kappa(T_{cc,\mathrm{ref}})$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| CLS `U101` | 2.0726 | 2.925 | 0.053665 | 0.077153 | 0.073184 | **0.119115** | 0.227576 |
| CLS `X252` | 2.3040 | 3.400 | 0.033373 | 0.063359 | 0.062038 | **0.094746** | 0.192404 |
| CLS `X253` | 2.5600 | 3.700 | 0.024724 | 0.046631 | 0.045552 | **0.069719** | 0.160207 |
| CLS `H105` | 2.7635 | 3.900 | 0.020242 | 0.032845 | 0.030612 | **0.049251** | 0.138943 |
| HadSpec $L/a_s=16$ | 1.9503 | 3.865 | 0.020974 | 0.029188 | 0.022201 | **0.042246** | 0.059273 |
| HadSpec $L/a_s=20$ | 2.4379 | 4.831 | 0.007982 | 0.012064 | 0.008570 | **0.016814** | 0.029246 |
| HadSpec $L/a_s=24$ | 2.9254 | 5.797 | 0.003038 | 0.004987 | 0.003308 | **0.006711** | 0.014431 |

This explains quantitatively why `X252`/`X253` (where $\sigma_\kappa(D^\star)$ and $\sigma_{\mathrm{th}}$ are nearly $2\times$ larger than $\sigma_m$, giving $\sigma_{\mathrm{sys}} = 0.095$ and $0.070$) benefit strictly from the **three-body** QC3 formalism over two-body LHC approximations, which neglect $e^{-|q_0^{D\pi}|L}$ and $e^{-2\kappa_{\mathrm{th}}L/\sqrt{3}}$ effects (`arXiv:2609.02840v1`).

---

## 5. Two-Body Coupled-Channel Relativistic BRH Reproduction on Published HadSpec Fits ($m_\pi \approx 391\ \mathrm{MeV}$)

We implement an independent Gauss–Legendre solver for the **two-body** coupled ${}^3S_1$–${}^3D_1$ relativistic BRH integral equation (`arXiv:2607.19009v1`, Eqs. (594)–(650), stable $D^\star$ at $m_\pi \approx 391\ \mathrm{MeV}$) using our Theorem T2 corrected OPE kernels and smooth regulator $H(k^\star) = \exp[-\hat\alpha(k^{\star 2} - q^{\star 2})]$, and also compare all four combinations of corrected vs. printed Eq. (725) and particle labels:

1. **Lüscher $g=0$ virtual bound state** (`Eqs. (897)–(902)`): $a_t E_{\mathrm{pole}} = \mathbf{0.683505}$ ($3872.739\ \mathrm{MeV}$), matching reported $0.683$. Under the paper's convention $\mathcal{K}^{-1} = \mathcal{M}^{-1} + i\rho$ ($\rho_{\mathrm{I}} = +i|q^\star|/(8\pi E^\star)$ below threshold), the sheet-II virtual-state pole satisfies $q^\star\cot\delta = +|q^\star|$ (whereas $-|q^\star|$ is the sheet-I bound-state condition); at $a_t E_{\mathrm{pole}} = 0.683505$, our solver confirms $a_t q^\star\cot\delta = +0.037494 = +a_t |q^\star|$ (see retracted `E8` note in Section 6).
2. **BRH reference fit `#3` ($\hat\alpha = 170$, $g = 12.57$, $a_t^2 p_{\mathrm{cut}}^2 = 0.03467$):**
   - Quadrature convergence (corrected kernels): $N_q \in \{20, 28, 36, 48\}$ agrees to all 8 reported digits: $a_t E_{\mathrm{pole}} = \mathbf{0.68196364 - i\,0.00448727}$ ($3864.006 - i\,25.425\ \mathrm{MeV}$, $\Gamma = 50.850\ \mathrm{MeV}$), matching `tab:pole_couplings` row 1 (`0.682(2) - i 0.005(1)`) within $-0.02\sigma$ in $\operatorname{Re}$ and $+0.51\sigma$ in $\operatorname{Im}$.
   - Hard-cutoff stability ($N_q=36$): increasing $a_t^2 p_{\mathrm{cut}}^2$ from $0.03467 \to 0.050 \to 0.070$ moves the pole only from $0.68196364 - i\,0.00448727$ to $0.68196508 - i\,0.00448687$ ($8.2\ \mathrm{keV}$).
   - Cauchy-contour residue factorization (corrected kernels):
     - $a_t c({}^3S_1) = 1.6684\,e^{i\,1.0011\,\pi/2}$ (published: $1.7(2)\,e^{i\,1.01(2)\,\pi/2}$),
     - $a_t c({}^3D_1) = 0.3632\,e^{-i\,1.0268\,\pi/2}$ (published: $0.31(4)\,e^{-i\,1.05(9)\,\pi/2}$).
   - **S-wave-only ablation:** removing ${}^3D_1$ shifts $E_{\mathrm{pole}}$ to $0.6813298 - i\,0.0046336$ ($\Delta\operatorname{Re} E = -3.591\ \mathrm{MeV}$, $\Delta\Gamma = +1.658\ \mathrm{MeV}$).
   - **Elastic unitarity above threshold** (rotated contour $k(t) = t - i\epsilon_c t(p_{\mathrm{cut}}-t)$): for $a_t E \in \{0.690, 0.695, 0.700, 0.705\}$, relative error in $\operatorname{Im}\mathcal{M} = \mathcal{M}^\dagger \rho \mathcal{M}$ lies in $[5.06\times 10^{-6}, 9.74\times 10^{-5}]$ and $\max |\rho \mathcal{M}|^2 \le 0.29699 < 1$.
3. **Coupling ramp ($g = 0 \to 12.57$, fixed ref `#3` $\mathcal{K}_0$):** $(g, \operatorname{Re} E, \Gamma)\ [\mathrm{MeV}] = (0, 3797.597, 0.000)$, $(4, 3811.474, 12.074)$, $(8, 3838.803, 35.155)$, $(10, 3851.237, 44.492)$, $(11, 3856.622, 47.755)$, $(12.57, 3864.006, 50.850)$ — turning on OPE drives the pole off the real axis into a subthreshold complex pair and shifts $\operatorname{Re} E$ upward by $+66.41\ \mathrm{MeV}$.
4. **Exchanged pion-mass trajectory (fixed ref `#3` $\mathcal{K}_0$, $g = 12.57$):**

| $m_\pi$ [MeV] | $\operatorname{Re} E_{\mathrm{pole}}$ [MeV] | $\Gamma$ [MeV] | $E_{\mathrm{lhc},1\pi}$ [MeV] | $\operatorname{Re} E - E_{\mathrm{lhc},1\pi}$ [MeV] |
|---:|---:|---:|---:|---:|
| 391.0 | 3864.016 | **50.789** | 3878.313 | $-14.297$ |
| 360.0 | 3864.972 | **44.275** | 3881.313 | $-16.341$ |
| 330.0 | 3865.709 | **37.780** | 3883.979 | $-18.270$ |
| 300.0 | 3866.227 | **31.110** | 3886.411 | $-20.184$ |
| 280.0 | 3866.405 | **27.046** | 3887.903 | $-21.498$ |

The width decreases monotonically by $-46.7\%$ from $50.79\ \mathrm{MeV}$ ($m_\pi=391\ \mathrm{MeV}$) to $27.05\ \mathrm{MeV}$ ($m_\pi=280\ \mathrm{MeV}$), independently confirming `arXiv:2607.19009v1` and agreeing closely with the $\Gamma \approx 30\ \mathrm{MeV}$ scale found in `arXiv:2505.05466v2` at $m_\pi \approx 280\ \mathrm{MeV}$.

### Table 3. Four-Variant Kernel Comparison on Reference Fit `#3` ($N_q = 36$)

| Kernel variant | $a_t E_{\mathrm{pole}}$ | $\Delta\operatorname{Re} E$ [MeV] | $\Delta\Gamma$ [MeV] | $a_t c({}^3S_1)$ | $a_t c({}^3D_1)$ | $z$-scores vs. pub ($\operatorname{Re}, \operatorname{Im}, |c_S|, \phi_S, |c_D|, \phi_D$) |
|---|---|---:|---:|---|---|---|
| Corrected both ($D^\star=1,D=2$; $2f+3\zeta$) | $0.681964 - i\,0.004487$ | $0.000$ | $0.000$ | $1.6684\,e^{i\,1.0011\pi/2}$ | $0.3632\,e^{-i\,1.0268\pi/2}$ | $-0.02, +0.51, -0.16, -0.45, +1.33, +0.26$ |
| Printed Eq. (725) only ($D^\star=1,D=2$; $2f+\zeta$) | $0.681978 - i\,0.004507$ | $+0.081$ | $+0.223$ | $1.6695\,e^{i\,1.0027\pi/2}$ | $0.3716\,e^{-i\,1.0472\pi/2}$ | $-0.01, +0.49, -0.15, -0.36, +1.54, +0.03$ |
| Printed labels only ($D=1,D^\star=2$; $2f+3\zeta$) | $0.682572 - i\,0.004541$ | $+3.450$ | $+0.605$ | $1.5999\,e^{i\,1.0142\pi/2}$ | $0.3753\,e^{-i\,1.0210\pi/2}$ | $+0.29, +0.46, -0.50, +0.21, +1.63, +0.32$ |
| Both printed ($D=1,D^\star=2$; $2f+\zeta$) | $0.682592 - i\,0.004559$ | $+3.560$ | $+0.808$ | $1.6003\,e^{i\,1.0161\pi/2}$ | $0.3864\,e^{-i\,1.0398\pi/2}$ | $+0.30, +0.44, -0.50, +0.31, +1.91, +0.11$ |

Re-solving the pole for each variant shows that the mass shifts are only $+0.081$ to $+3.560\ \mathrm{MeV}$ and the width shifts are $+0.223$ to $+0.808\ \mathrm{MeV}$; all four variants agree with the published pole and residues within $0.51\sigma$ on five of six observables ($\operatorname{Re} E, \operatorname{Im} E, |c_S|, \phi_S, \phi_D$) and within $2\sigma$ on $|c_D|$ (already $+1.33\sigma$ for the corrected kernels vs. $+1.54\sigma$ to $+1.91\sigma$ for the printed variants). Therefore, reproducing the published reference fit `#3` pole and residues **cannot** distinguish whether the authors' internal code used the corrected or printed Appendix A.3 formulas. At fixed `Ep_ref`, evaluating the printed Eq. (725) determinant gives $|\det| = 2.051\times 10^{-3}$ vs. $5.128\times 10^{-7}$ ($4.000\times 10^3\times$), which simply reflects evaluating the perturbed determinant off its shifted root ($0.681978 - i\,0.004507$).

---

## 6. Consolidated Primary-Literature Errata (11 Items: `E1`–`E7`, `E9`–`E12`; `E8` Retracted)

None of the items below is parsed automatically from arXiv `.tex` or PDF source files (`AUTOMATED_SOURCE_PARSE=0/11`); all inputs in `data/*.json` are manually transcribed. We therefore separate the **11 errata** explicitly by how each is verified in `scripts/verify_all.py`:
- **`checked_by_calculation` (4/11: `E1`, `E6`, `E7`, `E10`):** verified by arithmetic, SymPy symbolic algebra, or 80-dps Arb / numerical calculation on the transcribed expressions and parameters.
- **`manual_reading_only` (7/11: `E2`, `E3`, `E4`, `E5`, `E9`, `E11`, `E12`):** identified by reading the primary papers. For `E2`, `E4`, `E5`, and `E12`, `scripts/verify_all.py` only performs trivial string-equality or inequality assertions on manually transcribed values (for `E5`, the separate Table III AIC average $\Gamma = 56.12(14.13)\ \mathrm{MeV}$ is computed in `T4`); `E3`, `E9`, and `E11` are not tested programmatically.

| ID | Verification | Source & exact locator | Reported | Audit finding |
|---|---|---|---|---|
| **E1** | `checked_by_calculation` | `arXiv:2602.17204v1`, line 244 | $\chi^2/\mathrm{dof} = 5.58/5 = 1.17$ | $5.58/5 = 1.116000$ ($+4.84\%$) |
| **E2** | `manual_reading_only` | `arXiv:2602.17204v1`, line 271 & `RUB_seminar_Nov26.pdf`, slide 26 | $g M_D = 0.542(96)$ | Dimensionless HQET coupling $g$ (prior $g=0.55(10)$, line 266); script checks transcribed literal only |
| **E3** | `manual_reading_only` | `arXiv:2602.17204v1`, lines 108, 112, 122, 288, 291 | $\mathcal{K}_3^{\mathrm{iso},0}$ vs. $\mathcal{K}_3^{\mathrm{iso},1}$; $\mathcal{K}_{3,\mathrm{df}}$ vs. $\mathcal{K}_{\mathrm{df},3}$ | Inconsistent labels within same proceeding; reading note only |
| **E4** | `manual_reading_only` | `arXiv:2607.19009v1`, line 234 vs. Eq. (955), Tables II & III | $\chi^2/N_{\mathrm{dof}} = 27.98/31 = 0.90$ (ref `#3`, $\hat\alpha=170$) | $27.88/31$ for $\hat\alpha=170$; $27.98/31$ belongs to $\hat\alpha=110$; script checks transcribed `27.98 != 27.88` only |
| **E5** | `manual_reading_only` | `arXiv:2607.19009v1`, Eq. (309) vs. line 317 | $3854(15) - \frac{i}{2}55(14)\ \mathrm{MeV}$ vs. $\Gamma=54(14)\ \mathrm{MeV}$ | Script checks transcribed `55.0 != 54.0` only; separate `T4` AIC recompute gives $\Gamma = 56.12(14.13)\ \mathrm{MeV}$ |
| **E6** | `checked_by_calculation` | `arXiv:2607.19009v1`, line 693 (Sec. A.3) | Incoming $D=1, D^\star=2$; outgoing $D=3, D^\star=4$ | Algebra requires $D^\star=1, D=2; D^\star=3, D=4$ ($+13.2\%$ to $+25.0\%$ off-shell errors at $(0.08,0.13)\,a_t^{-1}$; ref `#3` pole shifts $+3.450\ \mathrm{MeV}$, so does not identify authors' code) |
| **E7** | `checked_by_calculation` | `arXiv:2607.19009v1`, Eq. (725) ($C_1^{1+}({}^3D_1\to{}^3D_1)$) | $-\zeta(2f+\zeta)$ | Exact term is $-\zeta(2f+3\zeta)$; diff $+g^2\zeta^2/6$, converting $O(p^{+4})$ barrier to $O(p^{-4})$ divergence at threshold (ref `#3` pole shifts $+0.081\ \mathrm{MeV}$, so does not identify authors' code) |
| **E9** | `manual_reading_only` | `arXiv:2607.19009v1`, lines 112/118, 773/779, 960 | Shared ORCID `0000-0003-1109-1473`; `\left[..\right)`; $\hat\alpha 170$ | Duplicate author ORCID, mismatched LaTeX delimiter, missing `=`; reading note only |
| **E10** | `checked_by_calculation` | `arXiv:2409.17059v3`, line 992 vs. line 1088 & `2505.05466v2` | $m_{D^*}/m_D = 1.0663$, $E_{DD^*}/m_D = 2.0663$ | $2049/1927 = 1.063311$, $E_{DD^*}/m_D = 2.063311$ ($+5.76\ \mathrm{MeV}$ shift) |
| **E11** | `manual_reading_only` | `arXiv:2409.17059v3`, line 1093 | Amplitude $\propto q_b^{2(\ell'+\ell)}$; $\cot\delta_{J=0}$ | Amplitude $\propto q_b^{\ell'+\ell}$ ($2(\ell'+\ell)$ is $|\mathcal{M}|^2$); $J=1$ not $J=0$; reading note only |
| **E12** | `manual_reading_only` | `arXiv:2202.10110v4` abs vs. Tab. I; `2405.15741v2` L110–111 | $-9.9_{-7.1}^{+3.6}$ vs. $-9.9_{-7.2}^{+3.6}$; `45 keV` virtual state | `2302.04505v3` Tab. I: $-59\ \mathrm{keV}$ virtual ($146.4\ \mathrm{MeV}$), $-45\ \mathrm{keV}$ bound ($135.0\ \mathrm{MeV}$); script checks transcribed `-7.1 != -7.2` only |

### Retracted `E8` (Notation Note Only — Removed from Errata Count)

In earlier revisions, we erroneously listed `arXiv:2607.19009v1` line 1303 ("does not cross $\sqrt{|q^\star|}$, as it would be required for a virtual bound state") as a sign error, asserting the condition was $-|q^\star|$. That claim was wrong and is **retracted**. With the paper's convention $\mathcal{K}^{-1} = \mathcal{M}^{-1} + i\rho$ and below-threshold sheet-I phase space $\rho_{\mathrm{I}} = +i|q^\star|/(8\pi E^\star)$:
- A **bound state** (sheet-I pole, $\mathcal{M}_{\mathrm{I}}^{-1} = \mathcal{K}^{-1} - i\rho_{\mathrm{I}} = 0$) satisfies $q^\star\cot\delta = -|q^\star|$.
- A **virtual bound state** (sheet-II pole, $\mathcal{M}_{\mathrm{II}}^{-1} = \mathcal{K}^{-1} + i\rho_{\mathrm{I}} = 0$) satisfies **$q^\star\cot\delta = +|q^\star|$**, matching the positive sign in the paper (and reproduced directly by our own $g=0$ virtual pole at $a_t E = 0.683505$, where $a_t q^\star\cot\delta = +0.037494 = +a_t|q^\star|$).

Only the minor notation slip $\sqrt{|q^\star|}$ for $+|q^\star| = +\sqrt{|q^{\star 2}|}$ (against the horizontal axis $a_t^2 q^{\star 2}$ of Fig. `qcot_plots`) remains as a reading note, and **`E8` is excluded from the 11-errata count**.

---

## 7. Open Remaining Work for Full Resolution of `PC-006250`

Completing `PC-006250` requires (i) public release of the `X252` and `X253` correlated finite-volume energy levels and covariance matrices across $I=1$ $DD$, $I=1/2$ $D\pi$, and $I=0$ $DD^*/DD\pi$; (ii) simultaneous QC3 fits across admissible $\mathcal{K}_{\mathrm{df},3}$ parametrizations, cutoff conventions, and level selections (including AIC weighting across model and cutoff variance); (iii) propagation of those constrained fits through the full three-body RFT integral equations with LSZ reduction at the $D^\star$ pole (explicitly checking moving-cut avoidance vs. $E_{c,1}, E_{c,2}$ and verifying stability under the $S$–$D$ mixing angle $\epsilon$); and (iv) quantifying residual $O(e^{-|q_0^{D\pi}|L})$ and $O(e^{-2\kappa_{\mathrm{th}}L/\sqrt{3}})$ finite-volume effects between `X252` and `X253`.

---

## 8. References

1. H. Alharazin et al., *Three-body study of the $T_{cc}(3875)^+$ from lattice QCD*, PoS LATTICE2025, 085, `https://arxiv.org/abs/2602.17204`.
2. A. Baião Raposo et al., Ruhr Hadron Seminar (10 Nov 2026), `https://indico.global/event/19734/attachments/78513/153413/RUB_seminar_Nov26.pdf`.
3. N. Pitanga Lachini & R. A. Briceño, *Resolving the $T_{cc}^+$ with $\pi$ Exchange from Lattice QCD*, `https://arxiv.org/abs/2607.19009`.
4. A. Baião-Raposo, R. Briceño & S. M. Dawid, *On the equivalence of left-hand-cut and three-body formalisms*, `https://arxiv.org/abs/2609.02840`.
5. M. T. Hansen, F. Romero-López & S. R. Sharpe, *Incorporating $DD\pi$ effects and left-hand cuts in lattice QCD studies of the $T_{cc}(3875)^+$*, `https://arxiv.org/abs/2401.06609`.
6. S. M. Dawid, F. Romero-López & S. R. Sharpe, *Finite- and infinite-volume study of $DD\pi$ scattering*, `https://arxiv.org/abs/2409.17059`.
7. S. M. Dawid, F. Romero-López & S. R. Sharpe, *Comparison of integral equations used to study $T_{cc}^+$ for a stable $D^*$*, `https://arxiv.org/abs/2505.05466`.
8. M. Padmanath & S. Prelovsek, *Signature of a doubly charm tetraquark pole in $DD^*$ scattering on the lattice*, `https://arxiv.org/abs/2202.10110`.
9. Y. Lyu, S. Aoki, T. Doi & T. Hatsuda, *Doubly Charmed Tetraquark $T_{cc}^+$ from Lattice QCD near Physical Point*, `https://arxiv.org/abs/2302.04505`.
10. M.-L. Du et al., *Role of Left-Hand Cut Contributions on Pole Extractions from Lattice Data: Case Study for $T_{cc}(3875)^+$*, `https://arxiv.org/abs/2303.09441`.
11. L. Meng, V. Baru, E. Epelbaum & A. A. Filin, *Solving the left-hand cut problem in lattice QCD: $T_{cc}(3875)^+$ from finite volume energy levels*, `https://arxiv.org/abs/2312.01930`.
12. S. Collins, A. Nefediev, M. Padmanath & S. Prelovsek, *Towards the quark mass dependence of $T_{cc}^+$ from lattice QCD*, `https://arxiv.org/abs/2402.14715`.
13. T. Whyte, D. J. Wilson & C. E. Thomas, *Near-threshold states in coupled $DD^\ast-D^\ast D^\ast$ scattering from lattice QCD*, `https://arxiv.org/abs/2405.15741`.
14. S. Prelovsek et al., *Doubly heavy tetraquarks from lattice QCD: Incorporating diquark-antidiquark operators and the left-hand cut*, `https://arxiv.org/abs/2504.03473`.
