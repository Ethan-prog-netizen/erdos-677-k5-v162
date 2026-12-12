# Erdős Problem #677 (k = 5) — Revision v163 (Scoped & Hardened Response to `z476hp`)

**Author:** Ethan Cheung Wang (`@Ethan-prog-netizen`, `cheungethan59@gmail.com`)  
**Scope:** Strictly $k = 5$ (supersedes `z476hp`).  
**Short Standalone Referee Note (5 pages):** `paper/Gaudron_Inputs_and_Reduction_Standalone_v163.pdf`  
**Full Manuscript:** `paper/Erdos677_k5_Complete_Closure_v163.pdf`  
**One-Command Audit (< 35 s):** `./run_v163_fixes_audit.sh`

## Claim Scope (Explicitly Separated by Verification Level)
- **Independently Verified by Two Independent Implementations:**
  1. Complete elementary reduction $L_5(m) = L_5(n) \implies R \in \{4/3, 3/2, 2, 3, 4, 6, 12\} \implies (t,y) \in H_R(\mathbb{Q})$ (`verify_k5_reduction_and_spotcheck_v163.py`, §1 of standalone PDF).
  2. Exact Mordell–Weil rank $4$ and $\mathrm{Sha}(J/\mathbb{Q})[2] = 0$ for $H_2$ and $H_{4/3}$ via two independent 2-descents (the site's own and `ab2_2selmer_h2_h43.gp`) with the kernel step explicitly cited to **Poonen–Schaefer (1997, Theorem 11.3)**.
  3. Complete written derivations and references for all three Gaudron height inputs (§§3–4 of standalone PDF):
     - **Faltings height** via the minimal-at-$2$ normal Gorenstein Weierstrass models $W'_2, W'_{4/3}$ ($z^2 + s_6 x^3 z = g_R(x)$), explicitly proving Serre's $R_1 + S_2$ at every prime including $p = 2$ and $p = 3$ (fixing the $p = 2$ non-reducedness of $y^2 = f_R(x)$), giving $h_F^{\mathrm{Del}}(J(H_2)) \le 4.5880$ ($a_{\mathrm{val}} = 27$) and $h_F^{\mathrm{Del}}(J(H_{4/3})) \le 6.3187$ ($a_{\mathrm{val}} = 36$).
     - **Arakelov height of $W_0$**: $h_{\mathrm{Ar}}(W_0) = \log(R_\Phi^2) \le \log 7 + 2\log M_{\mathrm{coeff}}$ via Néron-lattice surjectivity ($\varphi_7 = -1 \in \mathbb{Z}^\times$) + Cauchy–Binet.
     - **Canonical height of $P_{\lim}^-$**: exact Cassels–Flynn Kummer coordinates (checked on all $6$ rational degree-$1$ basis points) + universal integer duplication-quartic bound $\frac{1}{3}\log M_\delta$, giving $\hat{h}_{2\Theta}(P_{\lim}^-) \le 11.4344$ ($H_2$) and $\le 15.7946$ ($H_{4/3}$).
  4. Independent 95-digit PARI/GP `intnum` period & Abel–Jacobi reproduction (`< 5e-61` vs. Python/mpmath certificate) and independent PARI/GP `qflll` final-stage LLL spot-checks (`10^6 -> 33 -> 24.72` for $H_2$; `10^6 -> 53 -> 41.77` for $H_{4/3}$), plus exact integer small-$v$ exclusion ($v \le 500$) across all 7 ratios.
- **Bundled Full-Closure Components Open for Specialist / Heavy Re-Run Audit:**
  - Line-by-line confirmation of Gaudron (2006, Prop. A.1 eqs. 111–113; Thm. 3.1) and Gaudron (2007, Thm. 1.2) numerical constants $c_{12}$–$c_{16}$ against the published texts;
  - Independent re-execution of the heavy C++20 $28{,}000$-digit AGM/LLL runs, 4D box scans, odd-prime saturation, and $H_{3/2}, H_4, H_6, H_{12}$ MWS runs.
