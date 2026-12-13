# Erdős Problem #677 (k = 5) — Revision v165.1 (Line-by-Line Gaudron 2006 Verification & Scoped Response to `z476hp`)

**Author:** Ethan Cheung Wang (`@Ethan-prog-netizen`, `cheungethan59@gmail.com`)  
**Scope:** Strictly $k = 5$ (supersedes `z476hp` and `v164`).  
**Short Standalone Referee Note (5–6 pages):** `paper/Gaudron_Inputs_and_Reduction_Standalone_v164.pdf`  
**Full Manuscript:** `paper/Erdos677_k5_Complete_Closure_v163.pdf`  
**One-Command Audit (~3 min, 17/17 checks + optional `--heavy-h2-h43` 28,000d C++20 AGM/LLL/box run):** `./run_v165_complete_audit.sh`

## Claim Scope (Explicitly Separated by Verification Level)
- **Independently Verified & Line-by-Line Checked Against Published Texts:**
  1. **Complete elementary reduction** $L_5(m) = L_5(n) \implies R \in \{4/3, 3/2, 2, 3, 4, 6, 12\} \implies (t,y) \in H_R(\mathbb{Q})$ (`verify_k5_reduction_and_spotcheck_v163.py`, §1 of standalone PDF).
  2. **Exact Mordell–Weil rank $4$ and $\mathrm{Sha}(J/\mathbb{Q})[2] = 0$** for $H_2$ and $H_{4/3}$ via two independent 2-descents (the site's own and `ab2_2selmer_h2_h43.gp`) with the kernel step explicitly cited to **Poonen–Schaefer (1997, Theorem 11.3)**, plus verified torsion triviality and $2$-, $3$-, $5$-saturation (`ab5_step1b_prime_saturation.py`).
  3. **Complete written derivations and references for all three Gaudron height inputs** (§§3–4 of standalone PDF):
     - **Faltings height** via the minimal-at-$2$ normal ($R_1 + S_2$) Gorenstein Weierstrass models $W'_2, W'_{4/3}$ ($z^2 + s_6 x^3 z = g_R(x)$), giving $h_F^{\mathrm{Del}}(J(H_2)) \le 4.5880$ ($a_{\mathrm{val}} = 27$) and $h_F^{\mathrm{Del}}(J(H_{4/3})) \le 6.3187$ ($a_{\mathrm{val}} = 36$).
     - **Arakelov height of $W_0$**: $\check{h}(W_0) \le \log 7 + 2\log M_{\mathrm{coeff}}$ via Néron-lattice surjectivity ($\varphi_7 = -1 \in \mathbb{Z}^\times$) + Cauchy–Binet.
     - **Canonical height of $P_{\lim}^-$**: exact Cassels–Flynn Kummer coordinates + universal integer duplication-quartic bound $\frac{1}{3}\log M_\delta$, giving $\hat{h}_{2\Theta}(P_{\lim}^-) \le 11.4344$ ($H_2$) and $\le 15.7946$ ($H_{4/3}$).
  4. **Line-by-line verification of Gaudron (2006) constants against the published NUMDAM PDF** (*Ann. Sci. ÉNS* 39 (2006), no. 5, pp. 699–773):
     - $\mathrm{h}_F$ normalization (p. 706, $\frac{1}{2}\log h^0(J, 2\Theta) = \log 2$), Theorem 3.1 parameters and $c_5$ (pp. 707–708, eqs. (8)–(11)), and Proposition A.1 conditions (1)–(5), $c_{20}$ eq. (111), all 7 terms of eq. (112), and all 4 exponents of eq. (113) (p. 767) match `verify_gaudron_lemma_v164.py` character-for-character.
     - **Explicitness clarification (Gaudron 2006 vs. 2007):** Inspection of Gaudron (2007, *J. Number Theory* 127, 220–261; arXiv:math/0410082v2, Theorem 1.2, p. 6) confirms that its outer constant $c_4$ is not made explicit in print. Therefore, **the unconditional explicit ceiling relies solely on Gaudron (2006)**: Proposition A.1 gives $\|n\|_\infty < 10^{622}$ ($H_2$) and $10^{623}$ ($H_{4/3}$), and Theorem 3.1 gives $10^{1848}$ ($H_2$) and $10^{1849}$ ($H_{4/3}$). The Gaudron (2007) $10^{9135}$ check is retained solely as a secondary conservative upper-envelope cross-check.
  5. **Independent numerical & local-filter verifications:** 95-digit PARI/GP `intnum` periods (`< 5e-61`), independent PARI/GP `qflll` final-stage LLL spot-checks (`10^6 -> 33 -> 24.72` for $H_2$; `10^6 -> 53 -> 41.77` for $H_{4/3}$), exact integer small-$v$ exclusion ($v \le 500$) across all 7 ratios, and 298/298 exact affine-locus MWS local-filter verification for $H_4$ and $H_6$ ($p \le 2000$).
- **Bundled Full-Closure Components Open for Heavy Independent Re-Run:**
  - Independent re-execution of the multi-hour C++20 $28{,}000$-digit AGM/LLL runs, 4D box scans, and full $H_{3/2}, H_4, H_6, H_{12}$ Mordell–Weil sieve runs.


## v165.1 Updates
- Bundled all 39 previously external `wave_v147`–`wave_v151` data files.
- Fixed path lookup in `ab5_step1c_stoll_index1.py` (Stoll index-1 unconditionally closes all odd primes >= 7 for H_2 and H_{4/3}).
- Expanded `run_v165_complete_audit.sh` to 17/17 live checks (including Stoll index-1, End(J)=Z for all 7 curves, H_3 live MWS, H_12 151-prime filter audit, and all 5 higher-rank curve audits) plus `--heavy-h2-h43` (compiles & runs 28,000-digit Richelot AGM + 6D exact-GS LLL + 254M-point 4D box scans for H_2 and H_{4/3} in ~86 s, matching bundled 28k-digit JSONs bit-for-bit).
