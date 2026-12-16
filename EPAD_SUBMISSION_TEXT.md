# EPAD Submission Text — Erdős Problem #677 ($k = 5$, Release v165.7)

**Repository & Release:** https://github.com/Ethan-prog-netizen/erdos-677-k5-v162/releases/tag/v165.7  
**Supersedes:** `8af42k` (v165.5)

### What v165.7 Delivers (Responding Directly to `8af42k` Across ALL 7 Curves)
1. **100% Standalone, Zero-JSON From-Scratch Verifier for ALL 7 Genus-2 Curves (`verifiers/ab2_gaudron_rank4/verify_k5_all7_curves_standalone.py`, Check 22):** Requires only Python 3 + `mpmath` + `sympy` (zero external certificates, ~116s) and independently derives from first principles for **all 7 curves** ($H_2, H_{4/3}, H_3, H_{3/2}, H_4, H_6, H_{12}$):
   - Integral models $y^2 = f_R(t)$, minimal-at-2 models $W'_R/\mathbb{Z}$, discriminants, and Serre $R_1 + S_2$ normality (Eisenstein $R_1$ on $U_0, U_\infty$ at $p=3$ for 5 curves, reduced for 2).
   - 65-digit symplectic period matrices ($|\tau_{12}-\tau_{21}| \le 1.25 \times 10^{-65}$), Faltings/Deligne heights $h_F^{\mathrm{Fal}}, h_F^{\mathrm{Del}}$, Gaudron $\mathfrak{a}$, and $K_{L^2}$ ($V \ge 30$, monotonicity $f'_R > 0$, negative-sheet $Y_{\mathrm{ub}} < 0$).
   - Exact Kummer quartics $K_R$, exact integer duplication quartics $\delta_0\dots\delta_3$ ($M_\delta$, $C_h$, $\hat{h}_{2\Theta}(P_{\lim}^-)$), `120/120` $K_R(\delta(k)) \equiv 0 \pmod{10007}$ invariance + `120/120` tamper rejection (`+k1^4` in $\delta_3$) on every curve.
   - Full $r\times r$ Mordell–Weil height-pairing matrices $H$ (parallelogram law max err $\le 1.24 \times 10^{-34}$, $p$-adic budget $M = 800$ with $\max \sum e_n = 738 < 780$), exact regulators $R_G = \det(H)$, Sylvester minors certifying $\lambda_{\min}(H)$ + negative perturbation rejection ($\lambda_{\min} + 10^{-4}$).
   - Exact $\mathbb{F}_p/\mathbb{F}_{p^2}$ torsion ($\gcd = 1$) and full-rank $\ell \in \{2,3,5\}$-saturation matrices + irreducible degree-10 resultant proving $B_1 = [\infty^- - \infty^+] \notin 2J(H_R)(\mathbb{Q})$ on all 6 curves where $B_1$ is not a rational half.
   - Full per-curve summary tables & 5-Attack Hostile-Audit Scorecard in `K5_ALL7_CURVES_VERIFICATION_REPORT_v165_7.md` and deterministic JSON `verifiers/ab2_gaudron_rank4/k5_all7_curves_verified.json`.
2. **Published Exact 114-Term $H_2$ Duplication Quartics & Independent PARI/GP $H_{4\times 4}$ (`v165.6`):** All 114 integer terms of $\delta_0\dots\delta_3$ printed in Appendix A of `paper/Gaudron_Inputs_and_Reduction_Standalone_v164.pdf` and `certificates/h2_kummer_duplication_quartics_exact.{txt,json}`; `verifiers/ab2_gaudron_rank4/verify_h2_heights_pari.gp` recomputes $H_{4\times 4}$ in 110-digit PARI/GP (exact mod $p^{800}$): `max |H_Py - H_PARI| = 4.6086e-41 < 1e-35`, with dual Sylvester certificates for both $\lambda_{\min} > 0.06531$ and wide-margin $\lambda_{\min} > 0.06400$ (margin $1.31 \times 10^{-3}$, preserving Gaudron $10^{622}$, Stage-3 LLL $M_{\mathrm{out}} = 26$, and Stoll index-1).
3. **Full 22/22 Replayable Audit:**
   - Fast 7-curve standalone replay (~116s): `PYTHONDONTWRITEBYTECODE=1 python3 verifiers/ab2_gaudron_rank4/verify_k5_all7_curves_standalone.py`
   - Fast $H_2$ PARI/GP replay (4s): `gp -q verifiers/ab2_gaudron_rank4/verify_h2_heights_pari.gp`
   - Full 22/22 suite (including 2,060-digit FLINT `acb.integral` + PARI/GP `qflll` + exhaustive 4D box scans on $H_2, H_{4/3}$ and higher-rank MWS/LLL audits): `PYTHONDONTWRITEBYTECODE=1 ./run_v165_complete_audit.sh && sha256sum -c --strict SHA256SUMS`.
