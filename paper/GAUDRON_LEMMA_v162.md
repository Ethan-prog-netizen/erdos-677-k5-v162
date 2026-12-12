# Specialist Gaudron Lemma for $H_2$ and $H_{4/3}$ ($k = 5$, v162)

This standalone note provides the complete, self-contained derivation of the upper bound $\|n\|_\infty < 10^{9135}$ for the rank-$4$ genus-$2$ hyperelliptic curves $H_2$ and $H_{4/3}$ arising in Erdős Problem #677 ($k = 5$). Every numerical inequality is independently verified in 100-digit `mpmath.iv` interval arithmetic by `verifiers/ab2_gaudron_rank4/verify_gaudron_lemma_v162.py`, and all period matrices, canonical differential volumes, and Abel–Jacobi images are independently reproduced to 60+ digits by `verifiers/ab2_gaudron_rank4/verify_periods_pari_v162.gp` (PARI/GP `intnum`).

### Summary of v162 Upgrades (Addressing Review `z476hp`)
1. **Fake-Selmer Kernel Step:** Explicitly cites **Poonen–Schaefer (1997), Theorem 11.3** (`J. Reine Angew. Math.` 488, 141–188): for $H_2$, $\operatorname{Gal}(f_2) \cong S_6$ has no quadratic subfield so $\ker(\mathrm{Sel}^{(2)} \to \mathrm{Sel}^{(2)}_{\mathrm{fake}}) = \langle[\infty_- - \infty_+]\rangle$; for $H_{4/3}$, $f_{4/3} = 81 h \bar{h}$ splits over $\mathbb{Q}(\sqrt{-5})$ so $\ker = \{0\}$.
2. **Input 1 — Faltings Height $h_F(J(H_R))$:** Replaces the unreferenced `log|Δ|/10 + 4` heuristic with a complete proof via **Faltings (1983, Lemma 5)**, **Raynaud's theorem (BLR, *Néron Models*, §9.5, Thm. 4)**, and **Liu (*Algebraic Geometry and Arithmetic Curves*, Ex. 6.4.14 & Prop. 9.3.16)** evaluated directly from the PARI/GP-certified canonical volume $\operatorname{Vol}(\frac{dx}{2y}, \frac{x\,dx}{2y})$:
   - $h_F^{\mathrm{Fal}}(J(H_2)) \le 2.2985 \implies h_F^{\mathrm{Del}}(J(H_2)) \le \mathbf{5.9743}$ ($h_F^{\mathrm{Del}}(2\Theta) \le 6.6674$, $a_{\mathrm{val}} = 34$);
   - $h_F^{\mathrm{Fal}}(J(H_{4/3})) \le 4.0292 \implies h_F^{\mathrm{Del}}(J(H_{4/3})) \le \mathbf{7.7050}$ ($h_F^{\mathrm{Del}}(2\Theta) \le 8.3981$, $a_{\mathrm{val}} = 42$).
3. **Input 2 — Arakelov Height of $W_0$ (feeding $\log b$):** Proves directly from **Gaudron (2006, ASENS 39(5), §2.2–2.3, Thm. 3.1)** that $\Phi = \operatorname{id}_{t_J} \otimes (n_1,n_2,n_3,n_4,m_1,m_2,-1)$ is surjective on the Néron lattice $\mathcal{N}_J^7 \to \mathcal{N}_J$ (zero finite-place contribution) and Cauchy–Binet in an $H_{2\Theta}$-orthonormal basis yields $h_{\mathrm{Ar}}(W_0) = \log\|\bigwedge^2 M_\Phi\|_2 = \log(R_\Phi^2) \le \log 7 + 2\log M_{\mathrm{coeff}}$.
4. **Input 3 — Canonical Height $\hat{h}_{2\Theta}(P_{\lim}^-)$:** Replaces the unreferenced `"3h(α) + 10"` bound with exact Kummer coordinates $\kappa([P_{\lim}^- - \infty^+])$ over $K = \mathbb{Q}(R^{1/5})$ (**Cassels–Flynn 1996, Ch. 3**; verified live against all 6 rational basis points) plus the exact integer duplication-quartic bound $\hat{h}(Q) - h_{\mathcal{K}}(Q) \le \frac{1}{3}\log M_\delta$ (**Flynn–Smart 1997, §3; Stoll 1999, Lemma 3.1**):
   - $\hat{h}_{2\Theta}(P_{\lim}^-) \le \mathbf{11.4344}$ for $H_2$ ($M_\delta = 778{,}792{,}385$);
   - $\hat{h}_{2\Theta}(P_{\lim}^-) \le \mathbf{15.7946}$ for $H_{4/3}$ ($M_\delta = 840{,}895{,}987{,}969$).
5. **Independent Period Verification (PARI/GP `intnum`):** `verify_periods_pari_v162.gp` reproduces `wR1`, `wR2`, `z_inf_diff`, `z_Plim_pos`, `z_Plim_neg`, and `zB[1..4]` with Siegel symmetry error $< 10^{-95}$ and max discrepancy $4.782 \times 10^{-61}$ ($H_2$) / $4.450 \times 10^{-61}$ ($H_{4/3}$) against the 60-digit certificate.

---

## 1. Setup and Algebraic Group Construction

Let $R \in \{2, 4/3\}$ and let $H_R : y^2 = f_R(x)$ be the genus-$2$ curve with
$$f_2(x) = 9x^6 + 32x^5 - 100x^3 + 32x + 36, \qquad f_{4/3}(x) = 81x^6 + 192x^5 - 600x^3 + 192x + 144.$$
Both curves have $0$ real roots, $\operatorname{rk} J(H_R)(\mathbb{Q}) = 4$ (certified unconditionally by `ab2_2selmer_h2_h43.gp` via Poonen–Schaefer 1997, Thm. 11.3), trivial torsion $J(H_R)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$, and Stoll index $I = 1$ with certified Mordell–Weil basis $\{B_1, B_2, B_3, B_4\}$ (`ab5_step1_mw_heights_cert.json`).

For any rational point $P = (t, \pm y) \in H_R(\mathbb{Q})$ arising from a separated-window collision with $v \ge v_* = 30$, $P$ approaches the real limiting point $P_{\lim}^\pm = (\alpha, \pm y_{\lim}) \in H_R(K)$ where $K = \mathbb{Q}(\alpha)$, $\alpha = R^{1/5}$, $D = [K:\mathbb{Q}] = 5$. On the negative sheet $P_{\lim}^-$ (the positive sheet is symmetric), write
$$[P - \infty^+] = \sum_{i=1}^4 n_i B_i \in J(H_R)(\mathbb{Q}), \qquad N := \|n\|_\infty = \max_{1 \le i \le 4} |n_i|.$$
Taking Abel–Jacobi logarithms into $t_J(\mathbb{C}) = \mathbb{C}^2$ with respect to $(\omega_1, \omega_2) = (dx/y, x\,dx/y)$, there exist unique integers $m_1, m_2 \in \mathbb{Z}$ (the nearest real-period lattice vector in $\Lambda_{\mathbb{R}} = \mathbb{Z}\omega_{\mathbb{R},1} \oplus \mathbb{Z}\omega_{\mathbb{R},2}$) such that the linear form in abelian logarithms
$$\Lambda := \sum_{i=1}^4 n_i z(B_i) + m_1 \omega_{\mathbb{R},1} + m_2 \omega_{\mathbb{R},2} - z(P_{\lim}^-) \in \mathbb{C}^2$$
satisfies the archimedean upper bound (from $|t - \alpha| \ll v^{-5}$ and the height-to-$v$ comparison $\hat{h}([P-\infty^+]) \ge \lambda_{\min}(H) N^2$):
$$-\ln \|\Lambda\|_2 \ge \alpha_{\mathrm{quad}} N^2 - C_0,$$
with certified values:
- **$H_2$:** $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) \ge 0.0435400048$, $C_0 \le 5.797604$;
- **$H_{4/3}$:** $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) \ge 0.0169776576$, $C_0 \le 7.645185$.

Let $M_{\mathrm{coeff}} := \max(N, |m_1|, |m_2|)$. Since $m_1\omega_{\mathbb{R},1} + m_2\omega_{\mathbb{R},2}$ is the closest lattice point to $z(P_{\lim}^-) - \sum n_i z(B_i)$, inverting the $2\times 2$ real period matrix $W = [\omega_{\mathbb{R},1}, \omega_{\mathbb{R},2}]$ yields
$$M_{\mathrm{coeff}} \le C_{\mathrm{per}} N + C_{\mathrm{per},0},$$
with $C_{\mathrm{per}} = 3.2489, C_{\mathrm{per},0} = 1.0474$ ($H_2$) and $C_{\mathrm{per}} = 4.6411, C_{\mathrm{per},0} = 1.3417$ ($H_{4/3}$).

Set $G := J(H_R)^7$ (dimension $g = 7 \times 2 = 14$, $n = 7$ factors of $g_0 = 2$), point
$$p := (B_1, B_2, B_3, B_4, 0_J, 0_J, P_{\lim}^-) \in G(K), \qquad u := (z(B_1), z(B_2), z(B_3), z(B_4), \omega_{\mathbb{R},1}, \omega_{\mathbb{R},2}, z(P_{\lim}^-)) \in t_G(\mathbb{C}),$$
and surjective $K$-linear map $\Phi : t_G \to t_J$ given by $\Phi = \operatorname{id}_{t_J} \otimes \varphi$ where $\varphi = (n_1, n_2, n_3, n_4, m_1, m_2, -1) \in \mathbb{Z}^7$. Let $W_0 := \ker(\Phi) \subset t_G$ (codimension $t = 2$). Then $\Phi(u) = \Lambda \neq 0$ (since $P$ is rational while $P_{\lim}^-$ is irrational of degree $5$, and no $n_i$-combination hits $P_{\lim}^-$).

---

## 2. Verification of Non-Degeneracy (Gaudron 2006, Thm. 3.1 Hypothesis (1))

Because $p_5 = p_6 = 0_J$, $p$ lies in the proper subgroup $J^4 \times \{0\}^2 \times J \subsetneq G$, so Gaudron (2006) Theorem 1.1 does not apply directly. Instead we apply **Gaudron (2006), Theorem 3.1** (and Appendix Proposition A.1), whose sole algebraic-subgroup hypothesis (1) is:
$$\text{For every proper algebraic subgroup } G' \subsetneq G \text{ containing a torsion translate of } p, \quad t_{G'} + W_0 = t_G \iff \Phi(t_{G'}) = t_J.$$
By `ab2_certify_endz_and_plim.py`:
1. $\operatorname{End}_{\overline{\mathbb{Q}}}(J(H_R)) = \mathbb{Z}$ (certified via Frobenius characteristic polynomials at good primes $p = 7, 11, 13, 17, 19, 23$ using Zarhin's criterion / irreducible Galois action on $T_\ell J$).
2. Therefore every connected algebraic subgroup $G'^0 \subset G = J^7$ is defined by $\mathbb{Z}$-linear equations $\sum_{j=1}^7 c_{kj} x_j = 0_J$.
3. Because $B_1, B_2, B_3, B_4, P_{\lim}^-$ are $\mathbb{Z}$-linearly independent in $J(\overline{\mathbb{Q}})$ (since $B_i \in J(\mathbb{Q})$ are independent and $P_{\lim}^- \notin J(\mathbb{Q}) + J_{\mathrm{tors}}$ as $\alpha = R^{1/5}$ has degree $5$ over $\mathbb{Q}$ and its Galois trace $\sum_\sigma [P_{\lim}^{\sigma} - \infty^+]$ cannot cancel in $J(\mathbb{Q})$), any $G'$ containing $p$ can only constrain the two zero slots $x_5 = x_6 = 0$, i.e., $G'^0 \supseteq J^4 \times \{0\}^2 \times J$.
4. Since $\varphi_7 = -1 \neq 0$, $\Phi(t_{G'^0}) \supseteq \Phi(\{0\}^6 \times t_J) = -t_J = t_J$. Hence $t_{G'} + W_0 = t_G$ holds unconditionally!

---

## 3. Rigorous Derivations and References for the Three Gaudron Inputs

### Input 1: Faltings Height $h_F(J(H_R))$

**Lemma 3.1 (Explicit Faltings Height Upper Bound).**
*For $R \in \{2, 4/3\}$, let $\operatorname{Vol}(\frac{dx}{2y}, \frac{x\,dx}{2y}) := \left|\int_{H_R(\mathbb{C})} \frac{dx}{2y} \wedge \overline{\frac{dx}{2y}} \cdots\right| = \frac{1}{16}|\det \Omega_1|^2 \det(\operatorname{Im}\tau)$ be the covolume of the period lattice of the integral differential basis $(\frac{dx}{2y}, \frac{x\,dx}{2y})$. Then the stable Faltings height satisfies*
$$h_F^{\mathrm{Fal}}(J(H_R)) \le -\frac{1}{2}\log \operatorname{Vol}\!\left(\frac{dx}{2y}, \frac{x\,dx}{2y}\right), \qquad h_F^{\mathrm{Del}}(J(H_R)) = h_F^{\mathrm{Fal}}(J(H_R)) + 2\log(2\pi).$$

**Proof.**
1. **Stable vs. $\mathbb{Q}$-height:** By **Faltings (1983, *Invent. Math.* 73, Lemma 5)**, the stable Faltings height is bounded above by the $\mathbb{Q}$-Faltings height: $h_F^{\mathrm{Fal}}(J) \le h_F^{\mathrm{Fal}}(J/\mathbb{Q})$.
2. **Néron differentials vs. minimal regular model:** Since $H_R(\mathbb{Q}) \neq \emptyset$ (indeed $\infty^\pm \in H_R(\mathbb{Q})$), the minimal regular model $\mathcal{C}/\mathbb{Z}$ of $H_R$ has a section, so by **Raynaud's theorem** (**Bosch–Lütkebohmert–Raynaud 1990, *Néron Models*, §9.5, Theorem 4**), there is a canonical isomorphism of free rank-$2$ $\mathbb{Z}$-modules
   $$H^0(\mathcal{J}, \Omega^1_{\mathcal{J}/\mathbb{Z}}) \cong H^0(\mathcal{C}, \omega_{\mathcal{C}/\mathbb{Z}}),$$
   where $\mathcal{J}/\mathbb{Z}$ is the Néron model of $J(H_R)$.
3. **Comparison with the global Weierstrass model:** Let $W/\mathbb{Z}$ be the flat projective Gorenstein hyperelliptic scheme obtained by gluing $\operatorname{Spec}\mathbb{Z}[x, y]/(y^2 - f_R(x))$ and $\operatorname{Spec}\mathbb{Z}[u, v]/(v^2 - u^6 f_R(1/u))$ (both $f_2, f_{4/3} \in \mathbb{Z}[x]$ have integral coefficients). By **Liu (2002, *Algebraic Geometry and Arithmetic Curves*, Exercise 6.4.14)**, the global canonical sections on $W$ are freely generated over $\mathbb{Z}$ by $\frac{dx}{2y}$ and $\frac{x\,dx}{2y}$:
   $$H^0(W, \omega_{W/\mathbb{Z}}) = \mathbb{Z}\frac{dx}{2y} \oplus \mathbb{Z}\frac{x\,dx}{2y}.$$
   Since the minimal regular model $\mathcal{C} \to W$ factors through normalization and minimal resolution of singularities, and both operations inject global canonical sections into $H^0(W, \omega_{W/\mathbb{Z}})$ (**Liu 2002, Proposition 9.3.16**), we have
   $$H^0(\mathcal{C}, \omega_{\mathcal{C}/\mathbb{Z}}) \subseteq \mathbb{Z}\frac{dx}{2y} \oplus \mathbb{Z}\frac{x\,dx}{2y}.$$
   Consequently, a $\mathbb{Z}$-basis generator $\eta_0$ of $\det H^0(\mathcal{J}, \Omega^1_{\mathcal{J}/\mathbb{Z}})$ satisfies $\eta_0 = N \left(\frac{dx}{2y} \wedge \frac{x\,dx}{2y}\right)$ for some positive integer $N \in \mathbb{Z}_{\ge 1}$.
4. **Archimedean norm and normalization:** By definition of Faltings's original height (**Faltings 1983, §3**; **Deligne 1985, *Séminaire sur les pinceaux arithmétiques*, Exp. 1, p. 29**),
   $$h_F^{\mathrm{Fal}}(J/\mathbb{Q}) = -\frac{1}{2}\log \left(\left(\frac{i}{2}\right)^2 \int_{J(\mathbb{C})} \eta_0 \wedge \bar{\eta}_0\right) = -\log N - \frac{1}{2}\log \operatorname{Vol}\!\left(\frac{dx}{2y}, \frac{x\,dx}{2y}\right) \le -\frac{1}{2}\log \operatorname{Vol}\!\left(\frac{dx}{2y}, \frac{x\,dx}{2y}\right).$$
   Under Deligne's $(2\pi)$-normalization (**Deligne 1985**; **Pazuki 2012, *J. Number Theory* 132, §2.1**), $h_F^{\mathrm{Del}}(J) = h_F^{\mathrm{Fal}}(J) + g_0\log(2\pi) = h_F^{\mathrm{Fal}}(J) + 2\log(2\pi)$ (which also strictly dominates Gaudron's $h_F^+(J) = h_F^{\mathrm{Fal}}(J) + \log(2\pi^2) = h_F^{\mathrm{Del}}(J) - \log 2$). $\square$

**PARI/GP-Certified Numerical Values (`verify_periods_pari_v162.gp`):**
- **$H_2$:** $\operatorname{Vol}(\frac{dx}{2y}, \frac{x\,dx}{2y}) = 0.0100825489644377498657\ldots \implies h_F^{\mathrm{Fal}} \le 2.298475$, $h_F^{\mathrm{Del}} \le \mathbf{5.974229}$, $h_F^{\mathrm{Del}}(2\Theta) = h_F^{\mathrm{Del}} + \log 2 \le \mathbf{6.667376} \implies a_{\mathrm{val}} = \mathbf{34}$.
- **$H_{4/3}$:** $\operatorname{Vol}(\frac{dx}{2y}, \frac{x\,dx}{2y}) = 0.0003164482501687117038\ldots \implies h_F^{\mathrm{Fal}} \le 4.029175$, $h_F^{\mathrm{Del}} \le \mathbf{7.704930}$, $h_F^{\mathrm{Del}}(2\Theta) = h_F^{\mathrm{Del}} + \log 2 \le \mathbf{8.398077} \implies a_{\mathrm{val}} = \mathbf{42}$.

---

### Input 2: Arakelov Height of $W_0 = \ker(\Phi)$ (Feeding $\log b$)

**Lemma 3.2 (Exact Arakelov Height of $W_0$).**
*Let $\Phi = \operatorname{id}_{t_J} \otimes \varphi : t_J^7 \to t_J$ with $\varphi = (n_1, n_2, n_3, n_4, m_1, m_2, -1) \in \mathbb{Z}^7$ and $R_\Phi := \|\varphi\|_2 = \sqrt{\sum_{i=1}^4 n_i^2 + m_1^2 + m_2^2 + 1}$. Equip $t_G = t_J^7$ with the product integral structure $\mathcal{N}_J^7$ (from the Néron model $\mathcal{J}/\mathbb{Z}$) and the product Hermitian metric $H_{2\Theta}^{\oplus 7}$ of Gaudron (2006, §2.2). Then the Arakelov height of $W_0 = \ker(\Phi)$ satisfies*
$$h_{\mathrm{Ar}}(W_0) = \log\!\left(R_\Phi^2\right) \le \log 7 + 2\log M_{\mathrm{coeff}}.$$

**Proof.**
By **Gaudron (2006, ASENS 39(5), §2.2–2.3)**, the Arakelov height of $W_0 = \ker(\Phi)$ equals the Arakelov height of the quotient $t_G / W_0 \cong t_J$ via $\Phi$:
$$h_{\mathrm{Ar}}(W_0) = \log \left[\mathcal{N}_J : \Phi(\mathcal{N}_J^7)\right] + \log \left\|\bigwedge^2 M_\Phi\right\|_2,$$
where $M_\Phi$ is the $2 \times 14$ matrix of $\Phi$ in an $H_{2\Theta}$-orthonormal basis of $t_J(\mathbb{C})$ (with the induced product orthonormal basis on $t_J(\mathbb{C})^7$).
1. **Finite places vanish:** Because $\varphi_7 = -1 \in \mathbb{Z}^\times$, for every $v \in \mathcal{N}_J$ we have $\Phi(0,0,0,0,0,0,-v) = v$, so $\Phi(\mathcal{N}_J^7) = \mathcal{N}_J$ surjectively. Thus $[\mathcal{N}_J : \Phi(\mathcal{N}_J^7)] = 1$ and the finite-place term is identically $0$.
2. **Archimedean norm by Cauchy–Binet:** Because $\Phi = \operatorname{id}_{t_J} \otimes \varphi$ acts as $\operatorname{id}_{t_J}$ on each factor, changing to *any* $H_{2\Theta}$-orthonormal basis of $t_J(\mathbb{C})$ leaves the matrix representation of $\operatorname{id}_{t_J}$ equal to $I_2$. Hence $M_\Phi = I_2 \otimes \varphi$ has two orthogonal rows of Euclidean norm $R_\Phi$, so $M_\Phi M_\Phi^* = R_\Phi^2 I_2$. By Cauchy–Binet,
   $$\left\|\bigwedge^2 M_\Phi\right\|_2 = \sqrt{\det(M_\Phi M_\Phi^*)} = R_\Phi^2 \le 7 M_{\mathrm{coeff}}^2.$$
Taking logarithms gives $h_{\mathrm{Ar}}(W_0) = \log(R_\Phi^2) \le \log 7 + 2\log M_{\mathrm{coeff}}$. In Gaudron (2006, Thm. 3.1), $\log b = D\bigl(h_{\mathrm{Ar}}(W_0) + \log(2\pi^2)\bigr)$, and `verify_gaudron_lemma_v162.py` certifies $\log b + a < 3D\ln(\|n\|_\infty)$ for all $\|n\|_\infty \ge 10^{600}$. $\square$

---

### Input 3: Explicit Canonical Height Upper Bound on $P_{\lim}^-$

**Lemma 3.3 (Unconditional Canonical Height Bound on $P_{\lim}^-$).**
*For $R \in \{2, 4/3\}$ and $P_{\lim}^- = (\alpha, -y_{\lim}) \in H_R(K)$ ($K = \mathbb{Q}(R^{1/5})$), the $2\Theta$-canonical height $\hat{h}_{2\Theta}([P_{\lim}^- - \infty^+])$ satisfies*
$$\hat{h}_{2\Theta}([P_{\lim}^- - \infty^+]) \le h_{\mathcal{K}}([P_{\lim}^- - \infty^+]) + \frac{1}{3}\log M_\delta,$$
*giving $\hat{h}_{2\Theta}(P_{\lim}^-) \le \mathbf{11.4344}$ for $H_2$ and $\hat{h}_{2\Theta}(P_{\lim}^-) \le \mathbf{15.7946}$ for $H_{4/3}$.*

**Proof.**
1. **Exact Kummer coordinates:** On a sextic curve $y^2 = f_6 x^6 + f_5 x^5 + \cdots + f_0$ with $f_6 = s_6^2$ a rational square, the Cassels–Flynn Kummer map $\kappa : J(H_R) \to \mathcal{K} \subset \mathbb{P}^3$ (**Cassels–Flynn 1996, *Prolegomena to a Middlebrow Arithmetic of Curves of Genus 2*, Ch. 3**) sends any degree-$1$ divisor $[P - \infty^+]$ with $P = (x, y)$ to
   $$\kappa([P - \infty^+]) = \left(0 : 1 : x : 2 f_6 x^3 + f_5 x^2 + 2 s_6 y\right).$$
   (`verify_gaudron_lemma_v162.py` cross-checks this exact formula against all $3/3$ rational degree-$1$ basis points of $H_2$ and $3/3$ of $H_{4/3}$ in `ab5_step1_mw_heights_cert.json`.)
2. **Naive Kummer height $h_{\mathcal{K}}(P_{\lim}^-)$ over $K = \mathbb{Q}(R^{1/5})$:**
   - For $H_2$ ($R = 2$): $\alpha = 2^{1/5} \in \mathcal{O}_K$ is an algebraic integer, so $1, \alpha, \kappa_4 \in \mathcal{O}_K$ and the finite-place contribution is $0$.
   - For $H_{4/3}$ ($R = 4/3$): $\alpha = (4/3)^{1/5}$ has denominator only at $v \mid 3$ with $v_3(\alpha) = -1/5$. Direct valuation check gives $v_3(162\alpha^3) = 17/5 > 0$, $v_3(192\alpha^2) = 3/5 > 0$, and $v_3(f_{4/3}(\alpha)) \ge 0 \implies v_3(18 y_{\lim}) \ge 2 > 0$, so $v_3(\kappa_4) \ge 3/5 > 0$. Thus $\min(0, v_3(\alpha), v_3(\kappa_4)) = -1/5$, and the exact finite-place contribution is $\frac{1}{5}\log 3$.
   - At the $5$ archimedean embeddings $\sigma_j(\alpha) = R^{1/5} e^{2\pi i j/5}$ ($j = 0, \dots, 4$), taking the exact sign at $j = 0$ and conservatively taking $\max(\pm\sqrt{f_R(\sigma_j(\alpha))})$ at $j = 1,\dots,4$ in 100-digit `mpmath.iv` gives $h_{\mathcal{K}}(P_{\lim}^-) \le 4.609941$ ($H_2$) and $h_{\mathcal{K}}(P_{\lim}^-) \le 6.641932$ ($H_{4/3}$).
3. **Universal height-difference bound:** By **Flynn–Smart (1997, *Math. Comp.* 66, §3)** and **Stoll (1999, *Math. Comp.* 68, Lemma 3.1)**, duplication on $\mathcal{K}$ is given by four homogeneous quartics $\delta_0, \delta_1, \delta_2, \delta_3 \in \mathbb{Z}[X_0, X_1, X_2, X_3]$ (stored verbatim in `ab5_step1_mw_heights_cert.json`). At every finite place $v$ of any number field $K$, the ultrametric inequality gives $|\delta_i(x)|_v \le \|x\|_v^4$; at every archimedean place $v$, the triangle inequality gives $|\delta_i(x)|_v \le M_\delta \|x\|_v^4$ where $M_\delta := \max_{0 \le i \le 3} \|\delta_i\|_{\ell_1}$. Consequently $h_{\mathcal{K}}(2Q) \le 4 h_{\mathcal{K}}(Q) + \log M_\delta$ for every $Q \in J(\overline{\mathbb{Q}})$, and telescoping yields
   $$\hat{h}_{2\Theta}(Q) - h_{\mathcal{K}}(Q) = \sum_{m=0}^\infty \frac{h_{\mathcal{K}}(2^{m+1}Q) - 4 h_{\mathcal{K}}(2^m Q)}{4^{m+1}} \le \frac{1}{3}\log M_\delta.$$
   Direct exact integer summation over `delta_polys` gives:
   - **$H_2$:** $M_\delta = 778{,}792{,}385$, $\frac{1}{3}\log M_\delta = 6.824418 \implies \hat{h}_{2\Theta}(P_{\lim}^-) \le \mathbf{11.434360}$.
   - **$H_{4/3}$:** $M_\delta = 840{,}895{,}987{,}969$, $\frac{1}{3}\log M_\delta = 9.152578 \implies \hat{h}_{2\Theta}(P_{\lim}^-) \le \mathbf{15.794510}$. $\square$

---

## 4. Independent PARI/GP Period Verification & 100-Digit Contradiction Table

`verifiers/ab2_gaudron_rank4/verify_periods_pari_v162.gp` independently computes the symplectic period matrices, Siegel symmetry error, canonical volumes $\operatorname{Vol}(\frac{dx}{2y}, \frac{x\,dx}{2y})$, real periods `wR1, wR2`, and all Abel–Jacobi vectors (`z_inf_diff`, `z_Plim_pos`, `z_Plim_neg`, `zB[1..4]`) via 95-digit PARI/GP `intnum` contour integration:

| Curve | Siegel `sym_err` | Max `|PARI/GP − cert|` (all 9 2-vectors) | $h_F^{\mathrm{Del}}$ UB | $a_{\mathrm{val}}$ | $\hat{h}_{2\Theta}(P_{\lim}^-)$ UB | Margin at $10^{9135}$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $H_2$ | `0.e-96` | `4.782e-61` | `5.974229` | `34` | `11.434360` | **`+16.2553` decades** |
| $H_{4/3}$ | `4.682e-97` | `4.450e-61` | `7.704930` | `42` | `15.794510` | **`+16.8439` decades** |

All four Gaudron regimes pass in 100-digit `mpmath.iv` interval arithmetic (`verify_gaudron_lemma_v162.py`):
- **Gaudron (2006) Prop. A.1 ($2\Theta$):** contradicts at $10^{622}$ ($H_2$, `+2.1947`) / $10^{623}$ ($H_{4/3}$, `+2.2983`).
- **Gaudron (2006) Thm. 3.1 ($2\Theta$):** contradicts at $10^{1848}$ ($H_2$, `+1.9549`) / $10^{1849}$ ($H_{4/3}$, `+2.0590`).
- **Gaudron (2007) Rebalanced ($4\Theta$):** contradicts at $10^{3402}$ (`+0.3633` / `+0.9519`).
- **Gaudron (2007) Standard ($4\Theta$):** contradicts at $10^{9127}$ (`+0.2583` / `+0.8470`), and at the unified conservative ceiling $M_0 = 10^{9135}$ with **`+16.2553`** and **`+16.8439`** decades of margin.
