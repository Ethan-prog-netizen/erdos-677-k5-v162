# Erdős Problem #677 ($k = 5$) — Revision v162 (Response to Review of `z476hp`)

**Author:** Ethan Cheung Wang (`@Ethan-prog-netizen`, `cheungethan59@gmail.com`)  
**Supersedes:** `z476hp` (v161)  
**Main Manuscript:** `paper/Erdos677_k5_Complete_Closure_v162.pdf` (`paper/Erdos677_k5_Complete_Closure_v162.tex`)  
**Standalone Gaudron Lemma:** `paper/GAUDRON_LEMMA_v162.md`  
**One-Command Audit:** `./run_v162_fixes_audit.sh`

---

## What Changed in v162 (Addressing Every Item in the `z476hp` Review)

1. **Fake-Selmer Kernel Step — Poonen–Schaefer (1997), Theorem 11.3:**
   - Replaced the unchecked Stoll 2001 lemma numbers in `ab2_2selmer_h2_h43.gp` and the manuscript with **Poonen–Schaefer (1997, *J. Reine Angew. Math.* 488, Theorem 11.3)**:
     - For $H_2$: $\operatorname{Gal}(f_2) \cong S_6$ has no quadratic subfield, so $\ker(\mathrm{Sel}^{(2)} \to \mathrm{Sel}^{(2)}_{\mathrm{fake}}) = \langle[\infty_- - \infty_+]\rangle$ (dim $1$, giving $\dim \mathrm{Sel}^{(2)} \le 3 + 1 = 4$).
     - For $H_{4/3}$: $f_{4/3} = 81 h\bar{h}$ over $\mathbb{Q}(\sqrt{-5})$, so $\ker = \{0\}$ (giving $\dim \mathrm{Sel}^{(2)} = 4$).
   - Both ranks are unconditionally $4$ with $\Sha(J/\mathbb{Q})[2] = 0$ (now independently confirmed by the EPAD reviewer's own 2-descent).

2. **Rigorous Derivation & References for All Three Gaudron Inputs (`paper/GAUDRON_LEMMA_v162.md`, `verify_gaudron_lemma_v162.py`):**
   - **Input 1 — Faltings Height $h_F(J(H_R))$** (replaces `log|Δ|/10 + 4`):
     By **Faltings (1983, Lemma 5)**, **Raynaud's theorem (BLR 1990, *Néron Models*, §9.5 Thm. 4)** (using $\infty^\pm \in H_R(\mathbb{Q})$), and **Liu (2002, *Algebraic Geometry and Arithmetic Curves*, Ex. 6.4.14 & Prop. 9.3.16)**, $H^0(\mathcal{J}, \Omega^1_{\mathcal{J}/\mathbb{Z}}) \cong H^0(\mathcal{C}, \omega_{\mathcal{C}/\mathbb{Z}}) \subseteq \mathbb{Z}\frac{dx}{2y} \oplus \mathbb{Z}\frac{x\,dx}{2y}$, giving
     $$h_F^{\mathrm{Fal}}(J(H_R)) \le -\frac{1}{2}\log \operatorname{Vol}\!\left(\tfrac{dx}{2y}, \tfrac{x\,dx}{2y}\right), \qquad h_F^{\mathrm{Del}}(J(H_R)) = h_F^{\mathrm{Fal}} + 2\log(2\pi).$$
     Evaluated from the PARI/GP-certified volume:
     - $H_2$: $\operatorname{Vol} = 0.010082548964\ldots \implies h_F^{\mathrm{Fal}} \le 2.2985$, $h_F^{\mathrm{Del}} \le \mathbf{5.9743}$ ($h_F^{\mathrm{Del}}(2\Theta) \le 6.6674$, $a_{\mathrm{val}} = \mathbf{34}$).
     - $H_{4/3}$: $\operatorname{Vol} = 0.000316448250\ldots \implies h_F^{\mathrm{Fal}} \le 4.0292$, $h_F^{\mathrm{Del}} \le \mathbf{7.7050}$ ($h_F^{\mathrm{Del}}(2\Theta) \le 8.3981$, $a_{\mathrm{val}} = \mathbf{42}$).
   - **Input 2 — Arakelov Height of $W_0 = \ker(\Phi)$** (feeds $\log b$):
     By **Gaudron (2006, ASENS 39(5), §2.2–2.3, Thm. 3.1)**, $\Phi = \operatorname{id}_{t_J} \otimes (n_1,n_2,n_3,n_4,m_1,m_2,-1)$ has $\varphi_7 = -1 \in \mathbb{Z}^\times$, so $\Phi(\mathcal{N}_J^7) = \mathcal{N}_J$ surjectively (zero finite-place contribution). By Cauchy–Binet in an $H_{2\Theta}$-orthonormal basis of $t_J(\mathbb{C})$, $h_{\mathrm{Ar}}(W_0) = \log\|\bigwedge^2 M_\Phi\|_2 = \log(R_\Phi^2) \le \log 7 + 2\log M_{\mathrm{coeff}}$, certifying $\log b + a < 3D\ln(\|n\|_\infty)$ for all $\|n\|_\infty \ge 10^{600}$.
   - **Input 3 — Canonical Height $\hat{h}_{2\Theta}(P_{\lim}^-)$** (replaces `"3h(α) + 10"`):
     Uses exact Cassels–Flynn Kummer coordinates $\kappa([P-\infty^+]) = (0 : 1 : x : 2f_6 x^3 + f_5 x^2 + 2\sqrt{f_6}\,y)$ (**Cassels–Flynn 1996, Ch. 3**, cross-checked live on all $6$ rational degree-$1$ basis points) plus the universal integer duplication-quartic bound $\hat{h}_{2\Theta}(Q) - h_{\mathcal{K}}(Q) \le \frac{1}{3}\log M_\delta$ (**Flynn–Smart 1997, §3; Stoll 1999, Lemma 3.1**) computed directly from `delta_polys`:
     - $H_2$: $h_{\mathcal{K}} \le 4.6100$, $\frac{1}{3}\log(M_\delta = 778{,}792{,}385) = 6.8244 \implies \hat{h}_{2\Theta}(P_{\lim}^-) \le \mathbf{11.4344}$.
     - $H_{4/3}$: $h_{\mathcal{K}} \le 6.6420$, $\frac{1}{3}\log(M_\delta = 840{,}895{,}987{,}969) = 9.1526 \implies \hat{h}_{2\Theta}(P_{\lim}^-) \le \mathbf{15.7946}$.
   - All four Gaudron regimes pass in 100-digit `mpmath.iv` interval arithmetic with **`+16.2553`** ($H_2$) and **`+16.8439`** ($H_{4/3}$) decades of contradiction margin at $\|n\|_\infty = 10^{9135}$.

3. **Independent Period & Abel–Jacobi Verification via PARI/GP (`verify_periods_pari_v162.gp`):**
   - Pure PARI/GP script (zero Python dependency) computing the full symplectic period matrices, canonical volumes, `wR1`, `wR2`, `z_inf_diff`, `z_Plim_pos`, `z_Plim_neg`, and `zB[1..4]` via 95-digit double-exponential contour integration (`intnum`):
     - $H_2$: Siegel `sym_err = 0.e-96`; max discrepancy vs. Python/mpmath 60-digit certificate = **`4.782e-61`**.
     - $H_{4/3}$: Siegel `sym_err = 4.682e-97`; `2*G_0 == [inf^+ - inf^-] mod Lambda_R` error = `9.363e-97`; max discrepancy vs. certificate = **`4.450e-61`**.

---

## Quick Verification Commands

```bash
./run_v162_fixes_audit.sh
sha256sum -c SHA256SUMS
```
