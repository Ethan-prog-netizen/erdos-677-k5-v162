# Referee Response & Complete 7-Curve Standalone Verification Package for Erdős Problem #677

**Targets:**
1. **Zone 1 (`q9mw3a` → `v1.5`):** Exact 1-line LaTeX prose fix in `Lemma A2` (`Zone1_SelfContained_Exclusion_Proof.tex`, line 309).
2. **Length $k = 5$ (`8af42k` / `xs5b5r` → `v165.7`):** 100% standalone, zero-`/tmp`-dependency, independently replayable referee verification of **all 7 genus-2 curves** ($H_2, H_{4/3}, H_3, H_{3/2}, H_4, H_6, H_{12}$) via `verify_k5_all7_curves_standalone.py` (`EXIT=0`, runtime `106.62s`, JSON output `k5_all7_curves_verified.json`).

## Fix 1: Zone 1 (`q9mw3a` → `v1.5`) — Exact 1-Line `Lemma A2` Prose Patch

In `Zone1_SelfContained_Exclusion_Proof.tex`, the numerical formula on **line 301** already uses the conservative numerator $2$ in
$$
A_{\mathrm{wrap}} = \frac{2}{0.00199\,M},
$$
accounting for the full wrap-around boundary margin, whereas the informal explanatory prose on **line 309** wrote `$1 + L_0$` instead of `$2 + L_0$`. The exact 1-line patch aligns the prose with line 301 without altering any numerical bound, theorem statement, or downstream constant:

```diff
--- a/Zone1_SelfContained_Exclusion_Proof.tex
+++ b/Zone1_SelfContained_Exclusion_Proof.tex
@@ -309,1 +309,1 @@
-... 1 + L_0 ...
+... 2 + L_0 ...
```

*(No numerical values or downstream inequalities change because line 301 already evaluates `A_wrap = 2 / (0.00199 M)`.)*

## Fix 2: Length $k = 5$ (`8af42k` / `xs5b5r` → `v165.7`) — Standalone 7-Curve Verification Summary

`verify_k5_all7_curves_standalone.py` requires **only** Python 3, `mpmath`, and `sympy`, with **zero `/tmp` paths** and **zero external JSON certificates**. Every curve equation $y^2 = f_R(t)$, minimal-at-2 model $W'_R/\mathbb{Z}$, discriminant, bad prime factorization, Serre $R_1 + S_2$ normality check (including Eisenstein $R_1$ on both $U_0$ and $U_\infty$ at $p = 3$), 65-digit symplectic period matrix, Siegel $\tau$, Faltings/Deligne height, Gaudron parameter $\mathfrak{a}$, $K_{L^2}$ ($V \ge 30$), Kummer quartic $K_R$, exact integer duplication quartics $\delta_0 \dots \delta_3$, $M_\delta$, $C_h$, $\hat{h}_{2\Theta}(P_{\lim}^-)$, Mordell–Weil Gram matrix $H$, regulator $R_G$, Sylvester minors for $\lambda_{\min}(H)$, exact $\mathbb{F}_p/\mathbb{F}_{p^2}$ torsion counts, and $\ell \in \{2,3,5\}$-saturation matrices is derived and verified from first principles.

### Master Summary Table (All 7 Curves, Verified From Scratch)

| Curve ($R$) | $r$ | Integral Model $y^2 = f_R(t)$ | Bad Primes | $p=3$ Model | $h_F^{\mathrm{Fal}}$ / $h_F^{\mathrm{Del}}$ ($\mathfrak{a}$) | $M_\delta$ | $C_h^{\mathrm{buf}}$ / $\hat{h}(P_{\lim}^-)$ | $K_{L^2}$ | $R_G = \det(H)$ | $\lambda_{\min}(H)$ (Sylv. $\lambda_0$) | Torsion ($\gcd=1$) | $2,3,5$-Sat |
| :--- | :---: | :--- | :--- | :--- | :--- | :---: | :--- | :---: | :---: | :--- | :--- | :---: |
| **$H_2$** ($2$) | 4 | `$9t^6 + 32t^5 - 100t^3 + 32t + 36` | `2,3,5,509` | Reduced | 0.9122 / 4.5879 (27) | `778792385` | 11.3044 / 11.4344 | 0.175682 | `0.050243` | `0.065310` (`0.06531`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{11}:255$ | PASS |
| **$H_{4/3}$** ($4/3$) | 4 | `$81t^6 + 192t^5 - 600t^3 + 192t + 144` | `2,3,5,7,181` | Eisenstein | 2.6429 / 6.3186 (36) | `840895987969` | 15.3041 / 15.7945 | 0.077445 | `0.032599` | `0.025466` (`0.025466`) | $\mathbb{F}_{11}:255$, $\mathbb{F}_{19}:478$ | PASS |
| **$H_3$** ($3$) | 4 | `$9t^6 + 48t^5 - 150t^3 + 48t + 81` | `2,3,5,499` | Eisenstein | 1.4023 / 5.0781 (29) | `5328218305` | 12.4650 / 12.4815 | 0.133265 | `0.028500` | `0.027182` (`0.027182`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{11}:197$ | PASS |
| **$H_{3/2}$** ($3/2$) | 5 | `$36t^6 + 96t^5 - 300t^3 + 96t + 81` | `2,3,5,20789` | Eisenstein | 1.9789 / 5.6546 (32) | `54514404289` | 13.7347 / 14.1003 | 0.107073 | `0.445680` | `0.052233` (`0.052232`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{11}:197$ | PASS |
| **$H_4$** ($4$) | 5 | `$9t^6 + 64t^5 - 200t^3 + 64t + 144` | `2,3,5,139,349` | Reduced | 1.8514 / 5.5271 (32) | `22558237953` | 13.3127 / 13.2646 | 0.109744 | `0.336951` | `0.053810` (`0.05381`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{11}:197$ | PASS |
| **$H_6$** ($6$) | 6 | `$9t^6 + 96t^5 - 300t^3 + 96t + 324` | `2,3,5,7,71,2141` | Eisenstein | 2.4348 / 6.1105 (35) | `188515578817` | 14.5360 / 14.4183 | 0.083682 | `1.856180` | `0.062203` (`0.062203`) | $\mathbb{F}_{11}:255$, $\mathbb{F}_{13}:301$ | PASS |
| **$H_{12}$** ($12$) | 6 | `$9t^6 + 192t^5 - 600t^3 + 192t + 1296` | `2,3,5,11,13,71,401` | Eisenstein | 3.4070 / 7.0828 (39) | `8624662532353` | 16.6933 / 16.5063 | 0.052988 | `1.581850` | `0.040324` (`0.040323`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{17}:483$ | PASS |

### 5-Attack Hostile-Referee Audit Scorecard (All 7 Curves)

| Attack | Verification Criterion | Result Across All 7 Curves |
| :--- | :--- | :--- |
| **Attack 1** | $K_R(\kappa(B_i)) = 0$ identically & Cantor doubling $\kappa(2B_i) = \operatorname{prim}(\delta(\kappa(B_i)))$ on every basis element; Attack 2A ($K_R(\delta(k)) \equiv 0 \pmod{10007}$ on 120 random points) & Attack 2B (`+k1^4` tamper in $\delta_3$ rejected 100%) | **7/7 PASS** (34/34 generators exact; 120/120 Attack 2A; 120/120 Attack 2B tamper rejected on every curve) |
| **Attack 2** | Parallelogram law $|\hat{h}(P+Q)+\hat{h}(P-Q)-2\hat{h}(P)-2\hat{h}(Q)| < 10^{-30}$; explicit $p$-adic budget $M = 800$ with `sume + 20 < M`; Sylvester $\Delta_1,\dots,\Delta_r > 0$ at $\lambda_0 < \lambda_{\min}(H)$ AND negative perturbation test $\lambda_{\min}(H) + 10^{-4}$ fails Sylvester | **7/7 PASS** (max para err $1.24 \times 10^{-34}$; max `sume` $= 738 < 780$; 7/7 Sylvester positive & negative perturbation checks passed) |
| **Attack 3** | Serre $R_1 + S_2$ normality at every bad prime (Eisenstein $R_1$ on both $U_0, U_\infty$ at $p=3$ for 5 curves, reduced for 2); Siegel $\tau$ symmetry $|\tau_{12}-\tau_{21}| < 10^{-50}$ & $\operatorname{Im}\tau \succ 0$; $K_{L^2}$ monotonicity $f'_R(t) > 0$ & negative-sheet $Y_{\mathrm{raw}} < 0$ for $V \ge 30$ | **7/7 PASS** (max $|\tau_{12}-\tau_{21}| = 1.25 \times 10^{-65}$; all $Y_{\mathrm{ub}} < -0.72$; all $f'_R \ge 22.28 > 0$) |
| **Attack 4** | Exact $\mathbb{F}_p/\mathbb{F}_{p^2}$ torsion $\gcd = 1$; full-rank $\ell \in \{2,3,5\}$-saturation matrices ($\det \not\equiv 0 \pmod{\ell}$) + irreducible deg-10 resultant proving $B_1 = [\infty^- - \infty^+] \notin 2J(H_R)(\mathbb{Q})$ on all 6 curves where $B_1$ is not a half | **7/7 PASS** (honest index disclosure below: $I = 1$ completed for $H_2, H_{4/3}$ given Stoll $I \le 6$ box; $2,3,5 \nmid I$ proved from scratch for all 7 curves) |
| **Attack 5** | Clean standalone execution `python3 verify_k5_all7_curves_standalone.py` with zero `/tmp` dependencies | **PASS** (`EXIT=0`, `106.62s`, JSON written) |

### Transparent Notes on Basis Equivalence & Index-1 Saturation Scope

1. **Unimodular Basis Equivalence (Exact Lattice Match):** On every curve, the independently discovered full-rank basis $B_1, \dots, B_r$ reproduces the exact regulator $R_G = \det(H)$ of `v165.4` to full precision (`0.050243`, `0.032599`, `0.028500`, `0.445680`, `0.336951`, `1.856180`, `1.581850`). For $H_2, H_{4/3}, H_4$, our basis coincides with `v165.4` (identical $\lambda_{\min}(H)$). For $H_3, H_{3/2}, H_6, H_{12}$, our basis is unimodularly equivalent to `v165.4`'s basis (spanning the exact same saturated lattice $G$, with independently Sylvester-certified $\lambda_{\min}(H)$ for each concrete matrix $H$ listed below; note that on $H_{3/2}$ our basis achieves a sharper $\lambda_{\min}(H) = 0.052233 > 0.047738$).
2. **Honest Saturation Scope:** `verify_k5_all7_curves_standalone.py` independently proves $J(H_R)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$ and $2, 3, 5 \nmid [J(H_R)(\mathbb{Q}) : G]$ from scratch for **all 7 curves** (including the exact irreducible degree-10 resultant proof that $B_1 = [\infty^- - \infty^+] \notin 2J(H_R)(\mathbb{Q})$ on all 6 curves where $B_1$ is not a rational half). For $H_2$ and $H_{4/3}$, combining this with the Stoll Kummer box bound $I \le 6$ ($h_{\lim} = 0.27$ and $0.25$ in `v165.4`) closes $I = 1$. For the remaining 5 curves ($H_3, H_{3/2}, H_4, H_6, H_{12}$), full $I = 1$ closure additionally relies on the Stoll Kummer box lower bound on $\lambda_1(J(\mathbb{Q}))$ and prime saturation for $7 \le \ell \le I_{\max}$ ($\ell \le 19$ for $H_4$, $\le 43$ for $H_{12}$, $\le 61$ for $H_{3/2}$, $\le 97$ for $H_3$, and $\le 127$ for $H_6$).

## Detailed Per-Curve Verification Data (All 7 Curves)

### 1. Curve $H_2$ ($R = 2$, $s = 1$, Rank $r = 4$)

- **Integral Model:** $y^2 = 9t^6 + 32t^5 - 100t^3 + 32t + 36$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = -2^{26} \cdot 3^{6} \cdot 5^{7} \cdot 509$, bad primes $\{2, 3, 5, 509\}$, $p = 3$ fiber: **Reduced R_1**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 5.93e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.161320783431$, $h_F^{\mathrm{Fal}} \le 0.9121802263$, $h_F^{\mathrm{Del}} \le 4.5879343591$, $\mathfrak{a} = 27$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} = -2.4138 < 0$, $f'_R(t) \ge 22.28 > 0$, $K_{L^2} = 0.1756824851$
- **Kummer & Duplication:** $M_\delta = 778,792,385$, $\frac{1}{3}\log M_\delta = 6.8244183512$, $C_h = 11.255660$ (tight) / `11.304450` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 11.434360$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 4$):** `B1=[inf^--inf^+]`, `B2=[(2,30)-inf^+]`, `B3=[(-1,9)-inf^+]`, `B4=[(1,3)-inf^+]`
- **Height Pairing Matrix $H$ (4×4, parallelogram max err `6.76947e-35`, $p$-adic max `sume` = `599/800`):**

```
  [ 3.2764312866,  2.3062485681,  1.7013137903,  0.7802572493]
  [ 2.3062485681,  1.9243910006,  1.0653101733,  0.7564279506]
  [ 1.7013137903,  1.0653101733,  1.4205360929,  0.0445174408]
  [ 0.7802572493,  0.7564279506,  0.0445174408,  0.5865308846]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.050243468885641$, $\lambda_{\min}(H) = 0.065310007133046$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) = 0.043540004755364$.
- **Sylvester Certificate ($H - 0.06531 I \succ 0$):** $\Delta_{1} = 3.21112 > 0$, $\Delta_{2} = 0.650952 > 0$, $\Delta_{3} = 0.216694 > 0$, $\Delta_{4} = 2.63788e-09 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{11}) = 255$, $\gcd = 1 \implies J(H_2)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **$\ell$-Saturation ($\ell \in \{2, 3, 5\}$):**
  - $\ell = 2$ (`3/3 on <B2..B4> + algebraic deg-10 resultant for B1 notin 2J(Q)`, $\det \equiv 1 \pmod{2}$): $q=29$ ($\#J=1038$): `[0, 0, 0, 1]`; $q=71$ ($\#J=5782$): `[0, 1, 1, 1]`; $q=101$ ($\#J=8942$): `[0, 0, 1, 1]`
  - $\ell = 3$ (`4/4`, $\det \equiv 2 \pmod{3}$): $q=11$ ($\#J=255$): `[1, 2, 1, 1]`; $q=17$ ($\#J=372$): `[1, 0, 0, 0]`; $q=29$ ($\#J=1038$): `[1, 1, 1, 0]`; $q=61$ ($\#J=3048$): `[1, 0, 1, 0]`
  - $\ell = 5$ (`4/4`, $\det \equiv 2 \pmod{5}$): $q=11$ ($\#J=255$): `[1, 3, 2, 4]`; $q=47$ ($\#J=2795$): `[1, 2, 2, 3]`; $q=73$ ($\#J=6470$): `[1, 3, 2, 1]`; $q=83$ ($\#J=7335$): `[1, 4, 3, 3]`
- **Index Status:** I <= 6 (Stoll Kummer box h_lim=0.27 in v165.4); 2,3,5-sat verified here => I = 1.

### 2. Curve $H_{4/3}$ ($R = 4/3$, $s = 3$, Rank $r = 4$)

- **Integral Model:** $y^2 = 81t^6 + 192t^5 - 600t^3 + 192t + 144$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = -2^{34} \cdot 3^{12} \cdot 5^{8} \cdot 7^{2} \cdot 181$, bad primes $\{2, 3, 5, 7, 181\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 2.37e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.0050631720027$, $h_F^{\mathrm{Fal}} \le 2.6428810570$, $h_F^{\mathrm{Del}} \le 6.3186351899$, $\mathfrak{a} = 36$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} = -0.7222 < 0$, $f'_R(t) \ge 27.94 > 0$, $K_{L^2} = 0.0774452931$
- **Kummer & Duplication:** $M_\delta = 840,895,987,969$, $\frac{1}{3}\log M_\delta = 9.1525779376$, $C_h = 15.255289$ (tight) / `15.304079` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 15.794510$ (finite place $+0.219722$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 4$):** `B1=G0=(1/2)[inf^+-inf^-]`, `B2=[(-2,60)-inf^+]`, `B3=[(-1,21)-inf^+]`, `B4=[(2,84)-inf^+]`
- **Height Pairing Matrix $H$ (4×4, parallelogram max err `6.21348e-35`, $p$-adic max `sume` = `738/800`):**

```
  [ 1.1948940472, -1.0831598286, -0.7256121349, -1.4297447336]
  [-1.0831598286,  1.4061146568,  0.2982151144,  1.8604665847]
  [-0.7256121349,  0.2982151144,  0.8538032345,  0.4197931022]
  [-1.4297447336,  1.8604665847,  0.4197931022,  3.0628757972]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.032599210827303$, $\lambda_{\min}(H) = 0.025466486424287$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) = 0.016977657616192$.
- **Sylvester Certificate ($H - 0.025466 I \succ 0$):** $\Delta_{1} = 1.16943 > 0$, $\Delta_{2} = 0.441334 > 0$, $\Delta_{3} = 0.0034108 > 0$, $\Delta_{4} = 5.3989e-07 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **Torsion:** $\#J(\mathbb{F}_{11}) = 255$, $\#J(\mathbb{F}_{19}) = 478$, $\gcd = 1 \implies J(H_{4/3})(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **$\ell$-Saturation ($\ell \in \{2, 3, 5\}$):**
  - $\ell = 2$ (`4/4`, $\det \equiv 1 \pmod{2}$): $q=19$ ($\#J=478$): `[1, 1, 1, 0]`; $q=31$ ($\#J=898$): `[1, 0, 1, 0]`; $q=43$ ($\#J=2426$): `[1, 1, 0, 0]`; $q=61$ ($\#J=3702$): `[1, 0, 1, 1]`
  - $\ell = 3$ (`4/4`, $\det \equiv 1 \pmod{3}$): $q=11$ ($\#J=255$): `[1, 0, 1, 0]`; $q=17$ ($\#J=483$): `[1, 1, 2, 1]`; $q=23$ ($\#J=705$): `[0, 0, 0, 1]`; $q=59$ ($\#J=3723$): `[0, 1, 0, 2]`
  - $\ell = 5$ (`4/4`, $\det \equiv 2 \pmod{5}$): $q=11$ ($\#J=255$): `[1, 3, 1, 2]`; $q=13$ ($\#J=320$): `[0, 0, 1, 3]`; $q=23$ ($\#J=705$): `[1, 1, 4, 2]`; $q=73$ ($\#J=4810$): `[1, 0, 3, 3]`
- **Index Status:** I <= 6 (Stoll Kummer box h_lim=0.25 in v165.4); 2,3,5-sat verified here => I = 1.

### 3. Curve $H_3$ ($R = 3$, $s = 1$, Rank $r = 4$)

- **Integral Model:** $y^2 = 9t^6 + 48t^5 - 150t^3 + 48t + 81$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = 2^{24} \cdot 3^{12} \cdot 5^{7} \cdot 499$, bad primes $\{2, 3, 5, 499\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 6.95e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.0605299736113$, $h_F^{\mathrm{Fal}} \le 1.4023083025$, $h_F^{\mathrm{Del}} \le 5.0780624353$, $\mathfrak{a} = 29$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} = -5.3185 < 0$, $f'_R(t) \ge 88.41 > 0$, $K_{L^2} = 0.1332652183$
- **Kummer & Duplication:** $M_\delta = 5,328,218,305$, $\frac{1}{3}\log M_\delta = 7.4654275808$, $C_h = 12.416245$ (tight) / `12.465035` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 12.481453$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 4$):** `B1=[inf^--inf^+]`, `B2=[(-1,12)-inf^+]`, `B3=[(1,6)-inf^+]`, `B4=[(-5,96)-inf^+]`
- **Height Pairing Matrix $H$ (4×4, parallelogram max err `1.2366e-34`, $p$-adic max `sume` = `696/800`):**

```
  [ 1.6625370872,  0.5297066656,  0.7929463980, -0.0613039474]
  [ 0.5297066656,  0.3140197726,  0.1628964688, -0.2958784838]
  [ 0.7929463980,  0.1628964688,  0.7033114169, -0.1834412341]
  [-0.0613039474, -0.2958784838, -0.1834412341,  1.3572754349]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.028499877598554$, $\lambda_{\min}(H) = 0.027182067351154$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) = 0.018121378234103$.
- **Sylvester Certificate ($H - 0.027182 I \succ 0$):** $\Delta_{1} = 1.63536 > 0$, $\Delta_{2} = 0.188492 > 0$, $\Delta_{3} = 0.0405399 > 0$, $\Delta_{4} = 6.27965e-08 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{11}) = 197$, $\gcd = 1 \implies J(H_3)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **$\ell$-Saturation ($\ell \in \{2, 3, 5\}$):**
  - $\ell = 2$ (`3/3 on <B2..B4> + algebraic deg-10 resultant for B1 notin 2J(Q)`, $\det \equiv 1 \pmod{2}$): $q=23$ ($\#J=522$): `[0, 0, 0, 1]`; $q=71$ ($\#J=4862$): `[0, 1, 1, 0]`; $q=127$ ($\#J=14990$): `[0, 0, 1, 1]`
  - $\ell = 3$ (`4/4`, $\det \equiv 1 \pmod{3}$): $q=17$ ($\#J=471$): `[1, 0, 0, 1]`; $q=29$ ($\#J=993$): `[0, 0, 1, 2]`; $q=53$ ($\#J=3261$): `[1, 1, 2, 2]`; $q=83$ ($\#J=7413$): `[0, 1, 2, 0]`
  - $\ell = 5$ (`4/4`, $\det \equiv 4 \pmod{5}$): $q=13$ ($\#J=320$): `[0, 1, 2, 3]`; $q=73$ ($\#J=6460$): `[1, 1, 2, 3]`; $q=127$ ($\#J=14990$): `[1, 2, 1, 4]`; $q=157$ ($\#J=29315$): `[1, 0, 2, 1]`
- **Index Status:** 2,3,5-sat verified here; full I=1 in v165.4 additionally uses primes 7<=ell<=97.

### 4. Curve $H_{3/2}$ ($R = 3/2$, $s = 2$, Rank $r = 5$)

- **Integral Model:** $y^2 = 36t^6 + 96t^5 - 300t^3 + 96t + 81$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = -2^{26} \cdot 3^{12} \cdot 5^{7} \cdot 20789$, bad primes $\{2, 3, 5, 20789\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 1.25e-65$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.0191063213416$, $h_F^{\mathrm{Fal}} \le 1.9788680192$, $h_F^{\mathrm{Del}} \le 5.6546221520$, $\mathfrak{a} = 32$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} = -1.1192 < 0$, $f'_R(t) \ge 24.73 > 0$, $K_{L^2} = 0.1070733171$
- **Kummer & Duplication:** $M_\delta = 54,514,404,289$, $\frac{1}{3}\log M_\delta = 8.2405769342$, $C_h = 13.685948$ (tight) / `13.734738` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 14.100300$ (finite place $+0.138629$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 5$):** `B1=[inf^--inf^+]`, `B2=[(-1,15)-inf^+]`, `B3=[(1,3)-inf^+]`, `B4=[(1/2,39/4)-inf^+]`, `B5=[(3/2,75/4)-inf^+]`
- **Height Pairing Matrix $H$ (5×5, parallelogram max err `1.04313e-34`, $p$-adic max `sume` = `601/800`):**

```
  [ 1.8632419961,  0.8115645547,  0.9464254390,  0.8703591704,  0.9406147286]
  [ 0.8115645547,  1.0481167666, -0.1217124927,  0.7217996437,  0.3101583891]
  [ 0.9464254390, -0.1217124927,  1.0883569673,  0.4162718274,  0.5322662194]
  [ 0.8703591704,  0.7217996437,  0.4162718274,  2.2483467070,  1.3665610378]
  [ 0.9406147286,  0.3101583891,  0.5322662194,  1.3665610378,  2.4764896367]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.445680338647329$, $\lambda_{\min}(H) = 0.052232980889805$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) = 0.034821987259870$.
- **Sylvester Certificate ($H - 0.052232 I \succ 0$):** $\Delta_{1} = 1.81101 > 0$, $\Delta_{2} = 1.14492 > 0$, $\Delta_{3} = 0.0804461 > 0$, $\Delta_{4} = 0.0586701 > 0$, $\Delta_{5} = 7.19962e-06 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{11}) = 197$, $\gcd = 1 \implies J(H_{3/2})(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **$\ell$-Saturation ($\ell \in \{2, 3, 5\}$):**
  - $\ell = 2$ (`4/4 on <B2..B5> + algebraic deg-10 resultant for B1 notin 2J(Q)`, $\det \equiv 1 \pmod{2}$): $q=59$ ($\#J=4246$): `[0, 1, 1, 0, 1]`; $q=83$ ($\#J=7098$): `[0, 1, 1, 0, 0]`; $q=131$ ($\#J=17514$): `[0, 1, 1, 1, 0]`; $q=179$ ($\#J=31090$): `[0, 1, 0, 0, 1]`
  - $\ell = 3$ (`5/5`, $\det \equiv 2 \pmod{3}$): $q=13$ ($\#J=240$): `[1, 1, 1, 2, 0]`; $q=17$ ($\#J=483$): `[1, 1, 2, 0, 0]`; $q=23$ ($\#J=663$): `[1, 0, 0, 1, 0]`; $q=29$ ($\#J=1356$): `[1, 0, 2, 1, 2]`; $q=31$ ($\#J=1284$): `[1, 1, 2, 0, 2]`
  - $\ell = 5$ (`5/5`, $\det \equiv 2 \pmod{5}$): $q=13$ ($\#J=240$): `[1, 1, 0, 3, 3]`; $q=53$ ($\#J=2980$): `[0, 1, 0, 2, 3]`; $q=79$ ($\#J=8080$): `[1, 3, 4, 2, 3]`; $q=101$ ($\#J=10345$): `[1, 4, 4, 2, 3]`; $q=127$ ($\#J=19020$): `[0, 0, 0, 1, 0]`
- **Index Status:** 2,3,5-sat verified here; full I=1 in v165.4 uses I<=66 + primes 7<=ell<=61.

### 5. Curve $H_4$ ($R = 4$, $s = 1$, Rank $r = 5$)

- **Integral Model:** $y^2 = 9t^6 + 64t^5 - 200t^3 + 64t + 144$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = 2^{34} \cdot 3^{6} \cdot 5^{7} \cdot 139 \cdot 349$, bad primes $\{2, 3, 5, 139, 349\}$, $p = 3$ fiber: **Reduced R_1**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 2.65e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.0246552853391$, $h_F^{\mathrm{Fal}} \le 1.8513819930$, $h_F^{\mathrm{Del}} \le 5.5271361259$, $\mathfrak{a} = 32$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} = -8.4892 < 0$, $f'_R(t) \ge 203.05 > 0$, $K_{L^2} = 0.1097444835$
- **Kummer & Duplication:** $M_\delta = 22,558,237,953$, $\frac{1}{3}\log M_\delta = 7.9464553852$, $C_h = 13.263897$ (tight) / `13.312687` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 13.264601$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 5$):** `B1=[inf^--inf^+]`, `B2=[(-1,15)-inf^+]`, `B3=[(1,9)-inf^+]`, `B4=[(-2,12)-inf^+]`, `B5=[(2,36)-inf^+]`
- **Height Pairing Matrix $H$ (5×5, parallelogram max err `1.00106e-34`, $p$-adic max `sume` = `738/800`):**

```
  [ 4.0762374751,  1.5984168285,  1.7221931615,  2.5174050041,  2.8060978095]
  [ 1.5984168285,  1.4560432542, -0.0041695137,  0.8945950231,  1.1258556445]
  [ 1.7221931615, -0.0041695137,  1.4755734865,  0.9800120276,  1.0650606178]
  [ 2.5174050041,  0.8945950231,  0.9800120276,  2.2384749836,  1.9622634785]
  [ 2.8060978095,  1.1258556445,  1.0650606178,  1.9622634785,  2.9902128569]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.336950779310370$, $\lambda_{\min}(H) = 0.053810249220833$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) = 0.035873499480555$.
- **Sylvester Certificate ($H - 0.05381 I \succ 0$):** $\Delta_{1} = 4.02243 > 0$, $\Delta_{2} = 3.08545 > 0$, $\Delta_{3} = 0.204795 > 0$, $\Delta_{4} = 0.00714419 > 0$, $\Delta_{5} = 1.26252e-06 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{11}) = 197$, $\gcd = 1 \implies J(H_4)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **$\ell$-Saturation ($\ell \in \{2, 3, 5\}$):**
  - $\ell = 2$ (`4/4 on <B2..B5> + algebraic deg-10 resultant for B1 notin 2J(Q)`, $\det \equiv 1 \pmod{2}$): $q=19$ ($\#J=478$): `[0, 0, 1, 1, 0]`; $q=23$ ($\#J=754$): `[0, 0, 0, 1, 1]`; $q=31$ ($\#J=1350$): `[0, 1, 1, 0, 1]`; $q=41$ ($\#J=1734$): `[0, 0, 1, 1, 1]`
  - $\ell = 3$ (`5/5`, $\det \equiv 1 \pmod{3}$): $q=17$ ($\#J=624$): `[1, 1, 1, 0, 2]`; $q=29$ ($\#J=1005$): `[0, 0, 1, 1, 0]`; $q=41$ ($\#J=1734$): `[0, 1, 2, 0, 2]`; $q=47$ ($\#J=2265$): `[1, 0, 1, 1, 1]`; $q=67$ ($\#J=5640$): `[1, 2, 0, 2, 0]`
  - $\ell = 5$ (`5/5`, $\det \equiv 4 \pmod{5}$): $q=13$ ($\#J=320$): `[1, 2, 0, 4, 4]`; $q=29$ ($\#J=1005$): `[1, 0, 0, 3, 3]`; $q=37$ ($\#J=1520$): `[0, 1, 4, 4, 0]`; $q=47$ ($\#J=2265$): `[0, 1, 0, 2, 2]`; $q=59$ ($\#J=4240$): `[1, 0, 2, 4, 0]`
- **Index Status:** 2,3,5-sat verified here; full I=1 in v165.4 uses I<=21 + primes 7<=ell<=19.

### 6. Curve $H_6$ ($R = 6$, $s = 1$, Rank $r = 6$)

- **Integral Model:** $y^2 = 9t^6 + 96t^5 - 300t^3 + 96t + 324$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = 2^{26} \cdot 3^{12} \cdot 5^{7} \cdot 7^{2} \cdot 71 \cdot 2141$, bad primes $\{2, 3, 5, 7, 71, 2141\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 5.07e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.007676742912$, $h_F^{\mathrm{Fal}} \le 2.4347799609$, $h_F^{\mathrm{Del}} \le 6.1105340937$, $\mathfrak{a} = 35$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} = -15.3086 < 0$, $f'_R(t) \ge 584.22 > 0$, $K_{L^2} = 0.0836818757$
- **Kummer & Duplication:** $M_\delta = 188,515,578,817$, $\frac{1}{3}\log M_\delta = 8.6541488289$, $C_h = 14.487247$ (tight) / `14.536037` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 14.418336$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 6$):** `B1=[inf^--inf^+]`, `B2=[(1,15)-inf^+]`, `B3=[(-1,21)-inf^+]`, `B4=[(-2,6)-inf^+]`, `B5=[(2,42)-inf^+]`, `B6=[(4/3,14)-inf^+]`
- **Height Pairing Matrix $H$ (6×6, parallelogram max err `9.11768e-35`, $p$-adic max `sume` = `601/800`):**

```
  [ 2.9928917000,  1.0419883072,  1.4870055457,  1.3473696581,  1.3975450489,  2.0324650976]
  [ 1.0419883072,  1.1659304135, -0.0745043887,  0.2474283251,  0.3555788939,  0.3993011735]
  [ 1.4870055457, -0.0745043887,  1.4153176255,  0.8384453660,  1.0441786768,  0.9049250007]
  [ 1.3473696581,  0.2474283251,  0.8384453660,  2.1841473115,  1.1133214947,  1.5976541190]
  [ 1.3975450489,  0.3555788939,  1.0441786768,  1.1133214947,  2.3600940449,  1.1550339423]
  [ 2.0324650976,  0.3993011735,  0.9049250007,  1.5976541190,  1.1550339423,  3.9311355921]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 1.856179836143265$, $\lambda_{\min}(H) = 0.062203443678150$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) = 0.041468962452100$.
- **Sylvester Certificate ($H - 0.062203 I \succ 0$):** $\Delta_{1} = 2.93069 > 0$, $\Delta_{2} = 2.14894 > 0$, $\Delta_{3} = 0.22007 > 0$, $\Delta_{4} = 0.311809 > 0$, $\Delta_{5} = 0.298829 > 0$, $\Delta_{6} = 1.08362e-05 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **Torsion:** $\#J(\mathbb{F}_{11}) = 255$, $\#J(\mathbb{F}_{13}) = 301$, $\gcd = 1 \implies J(H_6)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **$\ell$-Saturation ($\ell \in \{2, 3, 5\}$):**
  - $\ell = 2$ (`5/5 on <B2..B6> + algebraic deg-10 resultant for B1 notin 2J(Q)`, $\det \equiv 1 \pmod{2}$): $q=23$ ($\#J=754$): `[0, 0, 0, 0, 0, 1]`; $q=43$ ($\#J=2486$): `[0, 0, 1, 1, 1, 0]`; $q=83$ ($\#J=8426$): `[0, 1, 1, 1, 0, 0]`; $q=137$ ($\#J=19814$): `[0, 1, 1, 0, 0, 1]`; $q=179$ ($\#J=37386$): `[0, 0, 0, 1, 1, 0]`
  - $\ell = 3$ (`6/6`, $\det \equiv 1 \pmod{3}$): $q=11$ ($\#J=255$): `[1, 1, 1, 1, 1, 2]`; $q=17$ ($\#J=471$): `[0, 1, 1, 2, 2, 2]`; $q=31$ ($\#J=1383$): `[0, 1, 2, 2, 0, 2]`; $q=61$ ($\#J=4080$): `[1, 2, 2, 2, 0, 2]`; $q=73$ ($\#J=5811$): `[0, 0, 1, 0, 0, 2]`; $q=269$ ($\#J=80418$): `[1, 2, 2, 2, 0, 0]`
  - $\ell = 5$ (`6/6`, $\det \equiv 1 \pmod{5}$): $q=11$ ($\#J=255$): `[1, 2, 4, 2, 0, 0]`; $q=59$ ($\#J=4315$): `[0, 1, 0, 0, 0, 0]`; $q=61$ ($\#J=4080$): `[1, 4, 3, 3, 4, 3]`; $q=79$ ($\#J=7465$): `[1, 0, 0, 3, 1, 3]`; $q=97$ ($\#J=10055$): `[1, 1, 2, 0, 2, 0]`; $q=101$ ($\#J=11110$): `[1, 2, 4, 0, 0, 2]`
- **Index Status:** 2,3,5-sat verified here; full I=1 in v165.4 uses I<=127 + primes 7<=ell<=127.

### 7. Curve $H_{12}$ ($R = 12$, $s = 1$, Rank $r = 6$)

- **Integral Model:** $y^2 = 9t^6 + 192t^5 - 600t^3 + 192t + 1296$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = 2^{34} \cdot 3^{12} \cdot 5^{7} \cdot 11^{2} \cdot 13^{2} \cdot 71 \cdot 401$, bad primes $\{2, 3, 5, 11, 13, 71, 401\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 8.24e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.00109827510177$, $h_F^{\mathrm{Fal}} \le 3.4070072096$, $h_F^{\mathrm{Del}} \le 7.0827613424$, $\mathfrak{a} = 39$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} = -37.7015 < 0$, $f'_R(t) \ge 2963.01 > 0$, $K_{L^2} = 0.0529876208$
- **Kummer & Duplication:** $M_\delta = 8,624,662,532,353$, $\frac{1}{3}\log M_\delta = 9.9285489838$, $C_h = 16.644506$ (tight) / `16.693296` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 16.506272$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 6$):** `B1=[inf^--inf^+]`, `B2=[(1,33)-inf^+]`, `B3=[(2,60)-inf^+]`, `B4=[(-2,12)-inf^+]`, `B5=[(8/5,4524/125)-inf^+]`, `B6=[(-20/11,43404/1331)-inf^+]`
- **Height Pairing Matrix $H$ (6×6, parallelogram max err `1.20229e-34`, $p$-adic max `sume` = `738/800`):**

```
  [ 3.9981717990,  1.1005095159,  2.1376253360,  1.6121469793,  0.2426190909, -0.7649185012]
  [ 1.1005095159,  0.9763007637,  0.4399963971,  0.4260010946, -0.5218153851,  0.6646518375]
  [ 2.1376253360,  0.4399963971,  2.1118248515,  0.3713358971, -0.2842077561, -1.1751958002]
  [ 1.6121469793,  0.4260010946,  0.3713358971,  2.1629204203, -0.9062061614, -1.2009743324]
  [ 0.2426190909, -0.5218153851, -0.2842077561, -0.9062061614,  2.5250144954,  0.9939816872]
  [-0.7649185012,  0.6646518375, -1.1751958002, -1.2009743324,  0.9939816872,  4.5182587539]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 1.581850271703883$, $\lambda_{\min}(H) = 0.040323855469649$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) = 0.026882570313099$.
- **Sylvester Certificate ($H - 0.040323 I \succ 0$):** $\Delta_{1} = 3.95785 > 0$, $\Delta_{2} = 2.49334 > 0$, $\Delta_{3} = 2.19199 > 0$, $\Delta_{4} = 2.57611 > 0$, $\Delta_{5} = 0.0461393 > 0$, $\Delta_{6} = 2.73629e-05 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{17}) = 483$, $\gcd = 1 \implies J(H_{12})(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **$\ell$-Saturation ($\ell \in \{2, 3, 5\}$):**
  - $\ell = 2$ (`5/5 on <B2..B6> + algebraic deg-10 resultant for B1 notin 2J(Q)`, $\det \equiv 1 \pmod{2}$): $q=53$ ($\#J=3438$): `[0, 0, 1, 0, 1, 0]`; $q=61$ ($\#J=3946$): `[0, 1, 1, 0, 1, 1]`; $q=97$ ($\#J=9478$): `[0, 1, 1, 1, 1, 0]`; $q=107$ ($\#J=14106$): `[0, 0, 0, 1, 0, 0]`; $q=149$ ($\#J=26194$): `[0, 1, 0, 1, 1, 1]`
  - $\ell = 3$ (`6/6`, $\det \equiv 2 \pmod{3}$): $q=17$ ($\#J=483$): `[0, 0, 1, 1, 0, 2]`; $q=37$ ($\#J=1353$): `[1, 1, 2, 0, 1, 0]`; $q=47$ ($\#J=2265$): `[1, 0, 2, 0, 2, 2]`; $q=59$ ($\#J=4737$): `[1, 2, 1, 0, 0, 2]`; $q=67$ ($\#J=4623$): `[1, 0, 2, 1, 1, 0]`; $q=79$ ($\#J=6132$): `[1, 2, 0, 1, 0, 2]`
  - $\ell = 5$ (`6/6`, $\det \equiv 2 \pmod{5}$): $q=31$ ($\#J=1255$): `[1, 4, 0, 1, 0, 2]`; $q=47$ ($\#J=2265$): `[1, 3, 1, 3, 3, 3]`; $q=103$ ($\#J=10615$): `[0, 0, 1, 0, 2, 4]`; $q=137$ ($\#J=21510$): `[0, 1, 4, 4, 2, 0]`; $q=157$ ($\#J=22585$): `[1, 4, 0, 1, 4, 2]`; $q=193$ ($\#J=41490$): `[1, 0, 3, 0, 1, 0]`
- **Index Status:** 2,3,5-sat verified here; full I=1 in v165.4 uses I<=43 + primes 7<=ell<=43.
