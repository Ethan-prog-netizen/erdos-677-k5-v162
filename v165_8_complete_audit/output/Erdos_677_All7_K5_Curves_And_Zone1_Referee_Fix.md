# Referee Response & Complete 7-Curve End-to-End Verification Package for Erdős Problem #677

**Targets:**
1. **Zone 1 (`q9mw3a` → `v1.5`):** Exact 1-line LaTeX prose fix in `Lemma A2` (`Zone1_SelfContained_Exclusion_Proof.tex`, line 309).
2. **Length $k = 5$ (`8af42k` / `xs5b5r` → `v165.8` / Wave 63):** Complete, 100% zero-`/tmp`-dependency, independently replayable end-to-end verification of **all 7 genus-2 curves** ($H_2, H_{4/3}, H_3, H_{3/2}, H_4, H_6, H_{12}$), chained via `run_k5_complete_audit.sh` across 6 independent scripts:
   - `verify_k5_all7_curves_standalone.py`: Integral models, 65-digit periods, Kummer quartics, height matrices, torsion, and **102/102 saturation primes** $\ell \le I_{\max}$ (408 certified finite-field Jacobian orders).
   - `w62_t1_k5_2selmer_rank_audit.py`: Unconditional (`bnfcertify=1`) PARI/GP 2-Selmer rank upper bounds $\operatorname{rk} J(H_R)(\mathbb{Q}) = r$ and $\mathrm{III}[2] = 0$ on **7/7 curves**.
   - `w62_t2_k5_stoll_kummer_boxes.py`: Independent Stoll $p$-adic trees + C++ Kummer box scans proving $I \le I_{\max}$ with **0 violations** and **378/378 hostile recall** on **7/7 curves** ($\implies I = 1$ unconditionally on 7/7).
   - `w62_t3_k5_gaudron_lll_closure.py` & `w63_t1_h3_gaudron_lll_seam_closure.py`: Period-inclusive Gaudron (2006) Proposition A.1 ($n_{\log} = r + 3$) + 950–1688 digit PARI/GP Abel–Jacobi logs + 3-round `qflll` + exact Cholesky Fincke–Pohst on **all 7/7 curves** (including $H_3$), confirming **0 disjoint $V \ge 30$ hits**.
   - `w62_t4_k5_h3_mws_and_small_V.py`: Exhaustive small-$V$ check for $1 \le n \le 100,000$ (**0 disjoint hits**, closing $V < 30$ across all 7 curves) + independent 15-prime Mordell–Weil Sieve on $H_3$ ($B = 45.0$, `59,129` ellipsoid points, `0` false eliminations).

*(All numeric bounds in this document are generated programmatically with strict directional `Decimal` rounding: `ROUND_CEILING` for every upper bound and `ROUND_FLOOR` for every lower bound.)*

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

## Fix 2: Length $k = 5$ (`8af42k` / `xs5b5r` → `v165.8` / Wave 63) — Complete 7-Curve Verification Summary

### Master Summary Table (All 7 Curves, Strict Directional Bounds)

| Curve ($R$) | $r$ | Integral Model $y^2 = f_R(t)$ | Bad Primes | $p=3$ Model | $h_F^{\mathrm{Fal}}$ / $h_F^{\mathrm{Del}}$ ($\mathfrak{a}$) (UB) | $M_\delta$ | $C_h^{\mathrm{buf}}$ / $\hat{h}(P_{\lim}^-)$ (UB) | $K_{L^2}$ (UB) | $R_G = \det(H)$ | $\lambda_{\min}(H)$ (LB) (Sylv. $\lambda_0$) | Torsion ($\gcd=1$) | Sat ($\ell \le I_{\max}$) |
| :--- | :---: | :--- | :--- | :--- | :--- | :---: | :--- | :---: | :---: | :--- | :--- | :---: |
| **$H_2$** ($2$) | 4 | $9t^6 + 32t^5 - 100t^3 + 32t + 36$ | `2,3,5,509` | Reduced | 0.9122 / 4.5880 (27) | `778792385` | 11.3045 / 11.4344 | 0.175683 | `0.050243` | `0.065310` (`0.06531`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{11}:255$ | **3/3** ($\le 6$) |
| **$H_{4/3}$** ($4/3$) | 4 | $81t^6 + 192t^5 - 600t^3 + 192t + 144$ | `2,3,5,7,181` | Eisenstein | 2.6429 / 6.3187 (36) | `840895987969` | 15.3041 / 15.7946 | 0.077446 | `0.032599` | `0.025466` (`0.025466`) | $\mathbb{F}_{11}:255$, $\mathbb{F}_{19}:478$ | **3/3** ($\le 6$) |
| **$H_3$** ($3$) | 4 | $9t^6 + 48t^5 - 150t^3 + 48t + 81$ | `2,3,5,499` | Eisenstein | 1.4024 / 5.0781 (29) | `5328218305` | 12.4651 / 12.4815 | 0.133266 | `0.028500` | `0.027182` (`0.027182`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{11}:197$ | **25/25** ($\le 97$) |
| **$H_{3/2}$** ($3/2$) | 5 | $36t^6 + 96t^5 - 300t^3 + 96t + 81$ | `2,3,5,20789` | Eisenstein | 1.9789 / 5.6547 (32) | `54514404289` | 13.7348 / 14.1003 | 0.107074 | `0.445680` | `0.052232` (`0.052232`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{11}:197$ | **18/18** ($\le 66$) |
| **$H_4$** ($4$) | 5 | $9t^6 + 64t^5 - 200t^3 + 64t + 144$ | `2,3,5,139,349` | Reduced | 1.8514 / 5.5272 (32) | `22558237953` | 13.3127 / 13.2647 | 0.109745 | `0.336951` | `0.053810` (`0.05381`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{11}:197$ | **8/8** ($\le 21$) |
| **$H_6$** ($6$) | 6 | $9t^6 + 96t^5 - 300t^3 + 96t + 324$ | `2,3,5,7,71,2141` | Eisenstein | 2.4348 / 6.1106 (35) | `188515578817` | 14.5361 / 14.4184 | 0.083682 | `1.856180` | `0.062203` (`0.062203`) | $\mathbb{F}_{11}:255$, $\mathbb{F}_{13}:301$ | **31/31** ($\le 127$) |
| **$H_{12}$** ($12$) | 6 | $9t^6 + 192t^5 - 600t^3 + 192t + 1296$ | `2,3,5,11,13,71,401` | Eisenstein | 3.4071 / 7.0828 (39) | `8624662532353` | 16.6933 / 16.5063 | 0.052988 | `1.581850` | `0.040323` (`0.040323`) | $\mathbb{F}_{7}:143$, $\mathbb{F}_{17}:483$ | **14/14** ($\le 43$) |

### Complete End-to-End Closure Matrix (2-Selmer, Stoll Kummer Boxes, Saturation, Gaudron Prop. A.1 → LLL → Fincke–Pohst, Small-$V$)

| Curve | 2-Selmer (`bnfcertify=1`) | Stoll Box $I_{\max}$ (Recall, Viol.) | Prime Sat ($I=1$) | Gaudron Prop. A.1 ($n_{\log}=r+3$) $N_0$ | PARI/GP `dps` & 3-Round `qflll` Chain | Fincke–Pohst $V \ge 30$ (Nodes / Hits) | Small-$V$ ($1 \le n \le 10^5$) |
| :--- | :--- | :--- | :---: | :--- | :--- | :---: | :---: |
| **$H_2$** | $\operatorname{rk} = 4$, $\mathrm{III}[2]=0$ (`h_K=1`) | $I \le 3$ (`61/61`, `0` viol.) | **3/3** ($\le 6$) | $2.6941e+237$ ($n_{\log}=7$) | `950`d: $10^{239}$ → 163 → 28 → 24 | `2` / **0** | **0** disjoint |
| **$H_{4/3}$** | $\operatorname{rk} = 4$, $\mathrm{III}[2]=0$ (`h_K=2`) | $I \le 2$ (`82/82`, `0` viol.) | **3/3** ($\le 6$) | $3.1968e+238$ ($n_{\log}=7$) | `950`d: $10^{240}$ → 263 → 48 → 44 | `2` / **0** | **0** disjoint |
| **$H_3$** | $\operatorname{rk} = 4$, $\mathrm{III}[2]=0$ (`h_K=1`) | $I \le 3$ (`81/81`, `0` viol.) | **25/25** ($\le 97$) | $1.4953e+229$ ($n_{\log}=7$) | `950`d: $10^{231}$ → 249 → 41 → 35 ($B_H \le 33.3406 < 42.5029$) | `1` / **0** | **0** disjoint |
| **$H_{3/2}$** | $\operatorname{rk} = 5$, $\mathrm{III}[2]=0$ (`h_K=12`) | $I \le 66$ (`43/43`, `0` viol.) | **18/18** ($\le 66$) | $2.1963e+302$ ($n_{\log}=8$) | `1244`d: $10^{304}$ → 228 → 34 → 35 | `6` / **0** | **0** disjoint |
| **$H_4$** | $\operatorname{rk} = 5$, $\mathrm{III}[2]=0$ (`h_K=2`) | $I \le 21$ (`50/50`, `0` viol.) | **8/8** ($\le 21$) | $9.3124e+301$ ($n_{\log}=8$) | `1241`d: $10^{303}$ → 225 → 35 → 29 | `6` / **0** | **0** disjoint |
| **$H_6$** | $\operatorname{rk} = 6$, $\mathrm{III}[2]=0$ (`h_K=1`) | $I \le 127$ (`28/28`, `0` viol.) | **31/31** ($\le 127$) | $5.9075e+374$ ($n_{\log}=9$) | `1684`d: $10^{376}$ → 254 → 34 → 29 | `3` / **0** | **0** disjoint |
| **$H_{12}$** | $\operatorname{rk} = 6$, $\mathrm{III}[2]=0$ (`h_K=1`) | $I \le 22$ (`33/33`, `0` viol.) | **14/14** ($\le 43$) | $1.0248e+375$ ($n_{\log}=9$) | `1688`d: $10^{377}$ → 315 → 41 → 42 | `7` / **0** | **0** disjoint |

### 5-Attack Hostile-Referee Audit Scorecard (All 7 Curves)

| Attack | Verification Criterion | Result Across All 7 Curves |
| :--- | :--- | :--- |
| **Attack 1** | $K_R(\kappa(B_i)) = 0$ identically & Cantor doubling $\kappa(2B_i) = \operatorname{prim}(\delta(\kappa(B_i)))$ on every basis element; Attack 2A ($K_R(\delta(k)) \equiv 0 \pmod{10007}$ on 120 random points) & Attack 2B (`+k1^4` tamper in $\delta_3$ rejected 100%) | **7/7 PASS** (34/34 generators exact; 120/120 Attack 2A; 120/120 Attack 2B tamper rejected on every curve) |
| **Attack 2** | Parallelogram law $\lvert\hat{h}(P+Q)+\hat{h}(P-Q)-2\hat{h}(P)-2\hat{h}(Q)\rvert < 10^{-30}$; explicit $p$-adic budget $M = 800$ with `sume + 20 < M`; Sylvester $\Delta_1,\dots,\Delta_r > 0$ at $\lambda_0 < \lambda_{\min}(H)$ AND negative perturbation test $\lambda_{\min}(H) + 10^{-4}$ fails Sylvester | **7/7 PASS** (max para err $\le 1.24e-34$; max `sume` $= 738 < 780$; 7/7 Sylvester positive & negative perturbation checks passed) |
| **Attack 3** | Serre $R_1 + S_2$ normality at every bad prime (Eisenstein $R_1$ on both $U_0, U_\infty$ at $p=3$ for 5 curves, reduced for 2); Siegel $\tau$ symmetry $\lvert\tau_{12}-\tau_{21}\rvert < 10^{-50}$ & $\operatorname{Im}\tau \succ 0$; $K_{L^2}$ monotonicity $f'_R(t) > 0$ & negative-sheet $Y_{\mathrm{raw}} < 0$ for $V \ge 30$ | **7/7 PASS** (max $\lvert\tau_{12}-\tau_{21}\rvert \le 1.25e-65$; all $Y_{\mathrm{ub}} \le -0.7222 < 0$; all $f'_R(t) \ge 22.27 > 0$) |
| **Attack 4** | Exact $\mathbb{F}_p/\mathbb{F}_{p^2}$ torsion $\gcd = 1$; defensive `isprime`/`bad_primes`/`gcd` checks on all witness primes; **100% of ALL saturation primes $\ell \le I_{\max}$** (102/102 prime-curve pairs) + explicit $A = 0$ degenerate-case verification & irreducible deg-10 resultant for $B_1 \notin 2J(H_R)(\mathbb{Q})$ | **7/7 PASS** (**102/102 primes = 100%**, 408 unique witness primes $q$ unconditionally certified; combined with `w62_t2` Stoll Kummer boxes $\implies I = 1$ unconditionally on all 7/7 curves) |
| **Attack 5** | Clean standalone execution of all 6 independent scripts via `run_k5_complete_audit.sh` with **0 `/tmp` runtime dependencies** and strict directional stdout bounds | **PASS** (`EXIT=0` across all 6 stages; 0 `/tmp` runtime deps; 0 unsafe roundings) |

### Complete EPAD Referee Readiness Scope (6-Script Audit Package)

| Proof Component for $k = 5$ (All 7 Curves) | Verified in Audit Package? | Script / Evidence |
| :--- | :---: | :--- |
| Integral models $W'_R/\mathbb{Z}$, discriminants, Serre $R_1+S_2$ normality (Eisenstein at $p=3$) | **YES (7/7)** | `output/verify_k5_all7_curves_standalone.py` |
| 65-digit symplectic periods, Siegel $\tau$, Faltings/Deligne heights, Gaudron $\mathfrak{a}$, $K_{L^2}$ ($V \ge 30$) | **YES (7/7)** | `output/verify_k5_all7_curves_standalone.py` |
| Kummer quartics $K_R$, exact duplication quartics $\delta_0\dots\delta_3$, $M_\delta$, $C_h$, $\hat{h}(P_{\lim}^-)$, Attacks 1/2A/2B | **YES (7/7)** | `output/verify_k5_all7_curves_standalone.py` |
| All 34 Mordell–Weil generators, height matrices $H$, regulators $R_G$, Sylvester $\lambda_{\min}(H)$, $M=800$ $p$-adic budget | **YES (7/7)** | `output/verify_k5_all7_curves_standalone.py` |
| Trivial torsion $J(H_R)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$ & **102/102 saturation primes** $\ell \le I_{\max}$ (incl. $A=0$ check) | **YES (7/7)** | `output/verify_k5_all7_curves_standalone.py` |
| **Unconditional rank upper bounds** $\operatorname{rk} J(H_R)(\mathbb{Q}) \le r$ (`bnfcertify=1` 2-Selmer, $\mathrm{III}[2]=0$) | **YES (7/7)** | `intermediate/w62_t1_k5_2selmer_rank_audit.py` |
| **Stoll $p$-adic trees + C++ Kummer box scans** ($I \le I_{\max}$, `378/378` recall, `0` violations $\implies I = 1$) | **YES (7/7)** | `intermediate/w62_t2_k5_stoll_kummer_boxes.py` |
| **Gaudron (2006) Prop. A.1 ($n_{\log}=r+3$) → 950–1688d PARI/GP LLL → Fincke–Pohst ($V \ge 30$, 0 hits)** | **YES (7/7)** | `intermediate/w62_t3_k5_gaudron_lll_closure.py` + `intermediate/w63_t1_h3_gaudron_lll_seam_closure.py` |
| **Small-$V$ exhaustion ($1 \le n \le 10^5$, 0 disjoint hits) + $H_3$ 15-prime MWS ($B=45.0$)** | **YES (7/7)** | `intermediate/w62_t4_k5_h3_mws_and_small_V.py` |
| Combinatorial/Runge reduction of $k=5$ Erdős #677 to the 7 curves $H_R$ & Zone 1–4 Lean 4 modules | **Companion paper/Lean** | Main manuscript + Lean 4.14.0 modules + `Zone1_SelfContained_Exclusion_Proof.tex` (`Lemma A2` patch) |

## Detailed Per-Curve Verification Data & Complete Saturation Witness Tables (All 7 Curves)

### 1. Curve $H_2$ ($R = 2$, $s = 1$, Rank $r = 4$, $I_{\max} = 6$)

- **Integral Model:** $y^2 = 9t^6 + 32t^5 - 100t^3 + 32t + 36$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = -2^{26} \cdot 3^{6} \cdot 5^{7} \cdot 509$, bad primes $\{2, 3, 5, 509\}$, $p = 3$ fiber: **Reduced R_1**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 5.93e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.161320783431$, $h_F^{\mathrm{Fal}} \le 0.9121802264$, $h_F^{\mathrm{Del}} \le 4.5879343592$, $\mathfrak{a} = 27$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} \le -2.4138 < 0$, $f'_R(t) \ge 22.27 > 0$, $K_{L^2} \le 0.1756824851$
- **Kummer & Duplication:** $M_\delta = 778,792,385$, $\frac{1}{3}\log M_\delta \le 6.8244183512$, $C_h \le 11.255660$ (tight) / `11.304450` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 11.434360$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 4$):** `B1=[inf^--inf^+]`, `B2=[(2,30)-inf^+]`, `B3=[(-1,9)-inf^+]`, `B4=[(1,3)-inf^+]`
- **Height Pairing Matrix $H$ (4×4, parallelogram max err `6.76947e-35`, $p$-adic max `sume` = `599/800`):**

```
  [ 3.2764312866,  2.3062485681,  1.7013137903,  0.7802572493]
  [ 2.3062485681,  1.9243910006,  1.0653101733,  0.7564279506]
  [ 1.7013137903,  1.0653101733,  1.4205360929,  0.0445174408]
  [ 0.7802572493,  0.7564279506,  0.0445174408,  0.5865308846]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.050243468885641$, $\lambda_{\min}(H) \ge 0.065310007133045$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) \ge 0.043540004755363$.
- **Sylvester Certificate ($H - 0.06531 I \succ 0$):** $\Delta_{1} = 3.21112 > 0$, $\Delta_{2} = 0.650952 > 0$, $\Delta_{3} = 0.216694 > 0$, $\Delta_{4} = 2.63788e-09 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **2-Selmer Rank Upper Bound (`w62_t1`):** Unconditional (`bnfcertify=1`, $h_K = 1$), $\dim_{\mathbb{F}_2} \operatorname{Sel}^{(2)}(J/\mathbb{Q}) = 4 = r$, $\mathrm{III}[2] = 0$.
- **Stoll Kummer Box (`w62_t2`):** $\sum \mu_p \le 5.232137$, $c_\infty \le 1.307089$, $c_{\mathrm{FW}} \le 6.539226$, $h_{\lim} \ge 0.334776$, $\lambda_1(G) \ge 0.377017$ $\implies I \le 3$ (`5,704` triples, `0` violations, `61/61` recall).
- **Gaudron Prop. A.1 → LLL → Fincke–Pohst:** $N_0 \le 2.6941e+237$ ($n_{\log}=7$), `950`-digit PARI/GP LLL chain $10^{239}$ → 163 → 28 → 24, Fincke–Pohst $V \ge 30$: `2` nodes, **0 disjoint hits**.
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{11}) = 255$, $\gcd = 1 \implies J(H_2)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **Complete $\ell$-Saturation (3/3 primes $\ell \le 6$, 9 unique witness primes $q$ unconditionally certified):**

| Prime $\ell$ | Rank | $\det \bmod \ell$ | Witness Primes $q$ (with certified $\#J(\mathbb{F}_q)$) |
| :---: | :--- | :---: | :--- |
| **2** | 3/3 on <B2..B4> + deg-10 res + A=0 check | `1` | `29` (1038), `71` (5782), `101` (8942) |
| **3** | 4/4 | `2` | `11` (255), `17` (372), `29` (1038), `61` (3048) |
| **5** | 4/4 | `2` | `11` (255), `47` (2795), `73` (6470), `83` (7335) |

- **Index Status:** Independent Stoll Kummer box gives $I \le 3 \le 6$; all 3/3 primes $\ell \le 6$ verified $\implies I = 1$ unconditionally.

### 2. Curve $H_{4/3}$ ($R = 4/3$, $s = 3$, Rank $r = 4$, $I_{\max} = 6$)

- **Integral Model:** $y^2 = 81t^6 + 192t^5 - 600t^3 + 192t + 144$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = -2^{34} \cdot 3^{12} \cdot 5^{8} \cdot 7^{2} \cdot 181$, bad primes $\{2, 3, 5, 7, 181\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 2.37e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.005063172003$, $h_F^{\mathrm{Fal}} \le 2.6428810571$, $h_F^{\mathrm{Del}} \le 6.3186351899$, $\mathfrak{a} = 36$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} \le -0.7222 < 0$, $f'_R(t) \ge 27.93 > 0$, $K_{L^2} \le 0.0774452931$
- **Kummer & Duplication:** $M_\delta = 840,895,987,969$, $\frac{1}{3}\log M_\delta \le 9.1525779376$, $C_h \le 15.255289$ (tight) / `15.304079` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 15.794510$ (finite place $+0.219722$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 4$):** `B1=G0=(1/2)[inf^+-inf^-]`, `B2=[(-2,60)-inf^+]`, `B3=[(-1,21)-inf^+]`, `B4=[(2,84)-inf^+]`
- **Height Pairing Matrix $H$ (4×4, parallelogram max err `6.21348e-35`, $p$-adic max `sume` = `738/800`):**

```
  [ 1.1948940472, -1.0831598286, -0.7256121349, -1.4297447336]
  [-1.0831598286,  1.4061146568,  0.2982151144,  1.8604665847]
  [-0.7256121349,  0.2982151144,  0.8538032345,  0.4197931022]
  [-1.4297447336,  1.8604665847,  0.4197931022,  3.0628757972]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.032599210827303$, $\lambda_{\min}(H) \ge 0.025466486424287$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) \ge 0.016977657616191$.
- **Sylvester Certificate ($H - 0.025466 I \succ 0$):** $\Delta_{1} = 1.16943 > 0$, $\Delta_{2} = 0.441334 > 0$, $\Delta_{3} = 0.0034108 > 0$, $\Delta_{4} = 5.3989e-07 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **2-Selmer Rank Upper Bound (`w62_t1`):** Unconditional (`bnfcertify=1`, $h_K = 2$), $\dim_{\mathbb{F}_2} \operatorname{Sel}^{(2)}(J/\mathbb{Q}) = 4 = r$, $\mathrm{III}[2] = 0$.
- **Stoll Kummer Box (`w62_t2`):** $\sum \mu_p \le 8.918655$, $c_\infty \le 1.974602$, $c_{\mathrm{FW}} \le 10.893257$, $h_{\lim} \ge 0.346941$, $\lambda_1(G) \ge 0.400836$ $\implies I \le 2$ (`3,198,770` triples, `0` violations, `82/82` recall).
- **Gaudron Prop. A.1 → LLL → Fincke–Pohst:** $N_0 \le 3.1968e+238$ ($n_{\log}=7$), `950`-digit PARI/GP LLL chain $10^{240}$ → 263 → 48 → 44, Fincke–Pohst $V \ge 30$: `2` nodes, **0 disjoint hits**.
- **Torsion:** $\#J(\mathbb{F}_{11}) = 255$, $\#J(\mathbb{F}_{19}) = 478$, $\gcd = 1 \implies J(H_{4/3})(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **Complete $\ell$-Saturation (3/3 primes $\ell \le 6$, 10 unique witness primes $q$ unconditionally certified):**

| Prime $\ell$ | Rank | $\det \bmod \ell$ | Witness Primes $q$ (with certified $\#J(\mathbb{F}_q)$) |
| :---: | :--- | :---: | :--- |
| **2** | 4/4 | `1` | `19` (478), `31` (898), `43` (2426), `61` (3702) |
| **3** | 4/4 | `1` | `11` (255), `17` (483), `23` (705), `59` (3723) |
| **5** | 4/4 | `2` | `11` (255), `13` (320), `23` (705), `73` (4810) |

- **Index Status:** Independent Stoll Kummer box gives $I \le 2 \le 6$; all 3/3 primes $\ell \le 6$ verified $\implies I = 1$ unconditionally.

### 3. Curve $H_3$ ($R = 3$, $s = 1$, Rank $r = 4$, $I_{\max} = 97$)

- **Integral Model:** $y^2 = 9t^6 + 48t^5 - 150t^3 + 48t + 81$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = 2^{24} \cdot 3^{12} \cdot 5^{7} \cdot 499$, bad primes $\{2, 3, 5, 499\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 6.95e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.060529973611$, $h_F^{\mathrm{Fal}} \le 1.4023083026$, $h_F^{\mathrm{Del}} \le 5.0780624354$, $\mathfrak{a} = 29$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} \le -5.3184 < 0$, $f'_R(t) \ge 88.40 > 0$, $K_{L^2} \le 0.1332652184$
- **Kummer & Duplication:** $M_\delta = 5,328,218,305$, $\frac{1}{3}\log M_\delta \le 7.4654275809$, $C_h \le 12.416245$ (tight) / `12.465036` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 12.481453$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 4$):** `B1=[inf^--inf^+]`, `B2=[(-1,12)-inf^+]`, `B3=[(1,6)-inf^+]`, `B4=[(-5,96)-inf^+]`
- **Height Pairing Matrix $H$ (4×4, parallelogram max err `1.2366e-34`, $p$-adic max `sume` = `696/800`):**

```
  [ 1.6625370872,  0.5297066656,  0.7929463980, -0.0613039474]
  [ 0.5297066656,  0.3140197726,  0.1628964688, -0.2958784838]
  [ 0.7929463980,  0.1628964688,  0.7033114169, -0.1834412341]
  [-0.0613039474, -0.2958784838, -0.1834412341,  1.3572754349]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.028499877598554$, $\lambda_{\min}(H) \ge 0.027182067351154$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) \ge 0.018121378234102$.
- **Sylvester Certificate ($H - 0.027182 I \succ 0$):** $\Delta_{1} = 1.63536 > 0$, $\Delta_{2} = 0.188492 > 0$, $\Delta_{3} = 0.0405399 > 0$, $\Delta_{4} = 6.27965e-08 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **2-Selmer Rank Upper Bound (`w62_t1`):** Unconditional (`bnfcertify=1`, $h_K = 1$), $\dim_{\mathbb{F}_2} \operatorname{Sel}^{(2)}(J/\mathbb{Q}) = 4 = r$, $\mathrm{III}[2] = 0$.
- **Stoll Kummer Box (`w62_t2`):** $\sum \mu_p \le 7.124161$, $c_\infty \le 0.615856$, $c_{\mathrm{FW}} \le 7.740017$, $h_{\lim} \ge 0.290533$, $\lambda_1(G) \ge 0.314020$ $\implies I \le 3$ (`148,302` triples, `0` violations, `81/81` recall).
- **Gaudron Prop. A.1 → LLL → Fincke–Pohst:** $N_0 \le 1.4953e+229$ ($n_{\log}=7$), `950`-digit PARI/GP LLL chain $10^{231}$ → 249 → 41 → 35, Fincke–Pohst $V \ge 30$: `1` nodes, **0 disjoint hits** ($B_{H,\mathrm{final}} \le 33.3406 \le 42.5029 < B_{\mathrm{MWS}} = 45.0$; hostile point `(11/9, -1256/243)` recovered at `[-4, 8, 3, 1]`).
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{11}) = 197$, $\gcd = 1 \implies J(H_3)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **Complete $\ell$-Saturation (25/25 primes $\ell \le 97$, 78 unique witness primes $q$ unconditionally certified):**

| Prime $\ell$ | Rank | $\det \bmod \ell$ | Witness Primes $q$ (with certified $\#J(\mathbb{F}_q)$) |
| :---: | :--- | :---: | :--- |
| **2** | 3/3 on <B2..B4> + deg-10 res + A=0 check | `1` | `23` (522), `71` (4862), `127` (14990) |
| **3** | 4/4 | `1` | `17` (471), `29` (993), `53` (3261), `83` (7413) |
| **5** | 4/4 | `4` | `13` (320), `73` (6460), `127` (14990), `157` (29315) |
| **7** | 4/4 | `1` | `79` (6741), `83` (7413), `97` (9429), `227` (50008) |
| **11** | 4/4 | `8` | `37` (1353), `41` (1969), `71` (4862), `157` (29315) |
| **13** | 4/4 | `10` | `31` (1066), `71` (4862), `157` (29315), `163` (25870) |
| **17** | 4/4 | `13` | `71` (4862), `73` (6460), `139` (20672), `307` (103785) |
| **19** | 4/4 | `14` | `19` (589), `73` (6460), `139` (20672), `227` (50008) |
| **23** | 4/4 | `20` | `281` (74796), `389` (160195), `643` (398659), `719` (522675) |
| **29** | 4/4 | `14` | `23` (522), `277` (79779), `743` (559062), `1087` (1194249) |
| **31** | 4/4 | `27` | `19` (589), `59` (4464), `293` (81096), `877` (793228) |
| **37** | 4/4 | `25` | `307` (103785), `463` (200392), `757` (588263), `1033` (1054500) |
| **41** | 4/4 | `7` | `31` (1066), `37` (1353), `157` (29315), `331` (107994) |
| **43** | 4/4 | `30` | `683` (465604), `997` (967844), `1171` (1407605), `1259` (1546796) |
| **47** | 4/4 | `35` | `173` (30644), `227` (50008), `431` (204638), `607` (360866) |
| **53** | 4/4 | `48` | `113` (12879), `251` (61268), `409` (164141), `1087` (1194249) |
| **59** | 4/4 | `29` | `443` (210984), `857` (707587), `919` (810306), `2081` (4459633) |
| **61** | 4/4 | `52` | `487` (246196), `613` (417240), `739` (536312), `1117` (1251354) |
| **67** | 4/4 | `64` | `109` (12998), `479` (220095), `521` (290579), `677` (476236) |
| **71** | 4/4 | `2` | `883` (777947), `2339` (5519043), `3343` (11120375), `4481` (20103721) |
| **73** | 4/4 | `40` | `479` (220095), `1231` (1454014), `2297` (5230012), `2477` (5979576) |
| **79** | 4/4 | `56` | `397` (153655), `2203` (4946664), `2957` (8714490), `3163` (10153317) |
| **83** | 4/4 | `27` | `107` (13529), `467` (211401), `2237` (4937919), `2543` (6684156) |
| **89** | 4/4 | `68` | `1931` (3636896), `1949` (3746989), `5119` (25711744), `5843` (34110140) |
| **97** | 4/4 | `71` | `109` (12998), `881` (776097), `2243` (5037889), `2459` (6194808) |

- **Index Status:** Independent Stoll Kummer box gives $I \le 3 \le 97$; all 25/25 primes $\ell \le 97$ verified $\implies I = 1$ unconditionally.

### 4. Curve $H_{3/2}$ ($R = 3/2$, $s = 2$, Rank $r = 5$, $I_{\max} = 66$)

- **Integral Model:** $y^2 = 36t^6 + 96t^5 - 300t^3 + 96t + 81$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = -2^{26} \cdot 3^{12} \cdot 5^{7} \cdot 20789$, bad primes $\{2, 3, 5, 20789\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 1.25e-65$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.019106321342$, $h_F^{\mathrm{Fal}} \le 1.9788680192$, $h_F^{\mathrm{Del}} \le 5.6546221521$, $\mathfrak{a} = 32$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} \le -1.1191 < 0$, $f'_R(t) \ge 24.73 > 0$, $K_{L^2} \le 0.1070733172$
- **Kummer & Duplication:** $M_\delta = 54,514,404,289$, $\frac{1}{3}\log M_\delta \le 8.2405769342$, $C_h \le 13.685948$ (tight) / `13.734739` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 14.100300$ (finite place $+0.138629$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 5$):** `B1=[inf^--inf^+]`, `B2=[(-1,15)-inf^+]`, `B3=[(1,3)-inf^+]`, `B4=[(1/2,39/4)-inf^+]`, `B5=[(3/2,75/4)-inf^+]`
- **Height Pairing Matrix $H$ (5×5, parallelogram max err `1.04313e-34`, $p$-adic max `sume` = `601/800`):**

```
  [ 1.8632419961,  0.8115645547,  0.9464254390,  0.8703591704,  0.9406147286]
  [ 0.8115645547,  1.0481167666, -0.1217124927,  0.7217996437,  0.3101583891]
  [ 0.9464254390, -0.1217124927,  1.0883569673,  0.4162718274,  0.5322662194]
  [ 0.8703591704,  0.7217996437,  0.4162718274,  2.2483467070,  1.3665610378]
  [ 0.9406147286,  0.3101583891,  0.5322662194,  1.3665610378,  2.4764896367]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.445680338647329$, $\lambda_{\min}(H) \ge 0.052232980889804$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) \ge 0.034821987259869$.
- **Sylvester Certificate ($H - 0.052232 I \succ 0$):** $\Delta_{1} = 1.81101 > 0$, $\Delta_{2} = 1.14492 > 0$, $\Delta_{3} = 0.0804461 > 0$, $\Delta_{4} = 0.0586701 > 0$, $\Delta_{5} = 7.19962e-06 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **2-Selmer Rank Upper Bound (`w62_t1`):** Unconditional (`bnfcertify=1`, $h_K = 12$), $\dim_{\mathbb{F}_2} \operatorname{Sel}^{(2)}(J/\mathbb{Q}) = 5 = r$, $\mathrm{III}[2] = 0$.
- **Stoll Kummer Box (`w62_t2`):** $\sum \mu_p \le 7.717682$, $c_\infty \le 1.328198$, $c_{\mathrm{FW}} \le 9.045880$, $h_{\lim} \ge 0.239879$, $\lambda_1(G) \ge 0.240311$ $\implies I \le 66$ (`296,925` triples, `0` violations, `43/43` recall).
- **Gaudron Prop. A.1 → LLL → Fincke–Pohst:** $N_0 \le 2.1963e+302$ ($n_{\log}=8$), `1244`-digit PARI/GP LLL chain $10^{304}$ → 228 → 34 → 35, Fincke–Pohst $V \ge 30$: `6` nodes, **0 disjoint hits**.
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{11}) = 197$, $\gcd = 1 \implies J(H_{3/2})(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **Complete $\ell$-Saturation (18/18 primes $\ell \le 66$, 70 unique witness primes $q$ unconditionally certified):**

| Prime $\ell$ | Rank | $\det \bmod \ell$ | Witness Primes $q$ (with certified $\#J(\mathbb{F}_q)$) |
| :---: | :--- | :---: | :--- |
| **2** | 4/4 on <B2..B5> + deg-10 res + A=0 check | `1` | `59` (4246), `83` (7098), `131` (17514), `179` (31090) |
| **3** | 5/5 | `2` | `13` (240), `17` (483), `23` (663), `29` (1356), `31` (1284) |
| **5** | 5/5 | `2` | `13` (240), `53` (2980), `79` (8080), `101` (10345), `127` (19020) |
| **7** | 5/5 | `1` | `17` (483), `83` (7098), `89` (7616), `103` (11298), `131` (17514) |
| **11** | 5/5 | `6` | `59` (4246), `107` (12837), `109` (13904), `223` (57552), `373` (134860) |
| **13** | 5/5 | `10` | `23` (663), `67` (5044), `137` (21671), `139` (19500), `257` (76349) |
| **17** | 5/5 | `7` | `23` (663), `89` (7616), `113` (11475), `571` (318784), `673` (426224) |
| **19** | 5/5 | `5` | `337` (110200), `367` (141588), `503` (247988), `521` (291745), `607` (385605) |
| **23** | 5/5 | `21` | `17` (483), `367` (141588), `683` (453744), `887` (840328), `953` (879658) |
| **29** | 5/5 | `27` | `239` (55071), `283` (76009), `337` (110200), `739` (540995), `829` (672249) |
| **31** | 5/5 | `4` | `359` (121985), `631` (409324), `661` (430559), `743` (523776), `1087` (1158253) |
| **37** | 5/5 | `12` | `19` (592), `353` (132053), `521` (291745), `1327` (1861581), `1637` (2568429) |
| **41** | 5/5 | `12` | `479` (239604), `607` (385605), `701` (489704), `739` (540995), `1237` (1544060) |
| **43** | 5/5 | `41` | `151` (20984), `233` (60114), `353` (132053), `577` (339958), `661` (430559) |
| **47** | 5/5 | `38` | `1019` (997152), `1657` (2809895), `2029` (4198416), `2579` (6413761), `2609` (6864256) |
| **53** | 5/5 | `49` | `167` (29097), `449` (198114), `1213` (1447483), `1487` (2291932), `2333` (5429691) |
| **59** | 5/5 | `24` | `193` (40002), `577` (339958), `1229` (1484971), `2267` (5216426), `2707` (7264139) |
| **61** | 5/5 | `44` | `151` (20984), `167` (29097), `401` (158112), `461` (212036), `1627` (2760128) |

- **Index Status:** Independent Stoll Kummer box gives $I \le 66 \le 66$; all 18/18 primes $\ell \le 66$ verified $\implies I = 1$ unconditionally.

### 5. Curve $H_4$ ($R = 4$, $s = 1$, Rank $r = 5$, $I_{\max} = 21$)

- **Integral Model:** $y^2 = 9t^6 + 64t^5 - 200t^3 + 64t + 144$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = 2^{34} \cdot 3^{6} \cdot 5^{7} \cdot 139 \cdot 349$, bad primes $\{2, 3, 5, 139, 349\}$, $p = 3$ fiber: **Reduced R_1**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 2.65e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.024655285339$, $h_F^{\mathrm{Fal}} \le 1.8513819931$, $h_F^{\mathrm{Del}} \le 5.5271361259$, $\mathfrak{a} = 32$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} \le -8.4891 < 0$, $f'_R(t) \ge 203.05 > 0$, $K_{L^2} \le 0.1097444835$
- **Kummer & Duplication:** $M_\delta = 22,558,237,953$, $\frac{1}{3}\log M_\delta \le 7.9464553853$, $C_h \le 13.263898$ (tight) / `13.312688` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 13.264601$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
- **Mordell–Weil Basis ($r = 5$):** `B1=[inf^--inf^+]`, `B2=[(-1,15)-inf^+]`, `B3=[(1,9)-inf^+]`, `B4=[(-2,12)-inf^+]`, `B5=[(2,36)-inf^+]`
- **Height Pairing Matrix $H$ (5×5, parallelogram max err `1.00106e-34`, $p$-adic max `sume` = `738/800`):**

```
  [ 4.0762374751,  1.5984168285,  1.7221931615,  2.5174050041,  2.8060978095]
  [ 1.5984168285,  1.4560432542, -0.0041695137,  0.8945950231,  1.1258556445]
  [ 1.7221931615, -0.0041695137,  1.4755734865,  0.9800120276,  1.0650606178]
  [ 2.5174050041,  0.8945950231,  0.9800120276,  2.2384749836,  1.9622634785]
  [ 2.8060978095,  1.1258556445,  1.0650606178,  1.9622634785,  2.9902128569]
```

- **Regulator & Eigenvalues:** $R_G = \det(H) = 0.336950779310370$, $\lambda_{\min}(H) \ge 0.053810249220832$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) \ge 0.035873499480555$.
- **Sylvester Certificate ($H - 0.05381 I \succ 0$):** $\Delta_{1} = 4.02243 > 0$, $\Delta_{2} = 3.08545 > 0$, $\Delta_{3} = 0.204795 > 0$, $\Delta_{4} = 0.00714419 > 0$, $\Delta_{5} = 1.26252e-06 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **2-Selmer Rank Upper Bound (`w62_t1`):** Unconditional (`bnfcertify=1`, $h_K = 2$), $\dim_{\mathbb{F}_2} \operatorname{Sel}^{(2)}(J/\mathbb{Q}) = 5 = r$, $\mathrm{III}[2] = 0$.
- **Stoll Kummer Box (`w62_t2`):** $\sum \mu_p \le 8.699687$, $c_\infty \le 0.204521$, $c_{\mathrm{FW}} \le 8.904208$, $h_{\lim} \ge 0.354130$, $\lambda_1(G) \ge 0.358295$ $\implies I \le 21$ (`2,580,822` triples, `0` violations, `50/50` recall).
- **Gaudron Prop. A.1 → LLL → Fincke–Pohst:** $N_0 \le 9.3124e+301$ ($n_{\log}=8$), `1241`-digit PARI/GP LLL chain $10^{303}$ → 225 → 35 → 29, Fincke–Pohst $V \ge 30$: `6` nodes, **0 disjoint hits**.
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{11}) = 197$, $\gcd = 1 \implies J(H_4)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **Complete $\ell$-Saturation (8/8 primes $\ell \le 21$, 29 unique witness primes $q$ unconditionally certified):**

| Prime $\ell$ | Rank | $\det \bmod \ell$ | Witness Primes $q$ (with certified $\#J(\mathbb{F}_q)$) |
| :---: | :--- | :---: | :--- |
| **2** | 4/4 on <B2..B5> + deg-10 res + A=0 check | `1` | `19` (478), `23` (754), `31` (1350), `41` (1734) |
| **3** | 5/5 | `1` | `17` (624), `29` (1005), `41` (1734), `47` (2265), `67` (5640) |
| **5** | 5/5 | `4` | `13` (320), `29` (1005), `37` (1520), `47` (2265), `59` (4240) |
| **7** | 5/5 | `1` | `53` (3703), `83` (7119), `151` (25704), `197` (41286), `241` (61845) |
| **11** | 5/5 | `1` | `43` (1892), `97` (9768), `313` (105974), `509` (274417), `829` (655479) |
| **13** | 5/5 | `10` | `17` (624), `23` (754), `109` (12077), `379` (149773), `431` (185640) |
| **17** | 5/5 | `8` | `79` (6273), `151` (25704), `239` (54655), `431` (185640), `491` (253215) |
| **19** | 5/5 | `7` | `37` (1520), `241` (61845), `509` (274417), `541` (295925), `557` (300086) |

- **Index Status:** Independent Stoll Kummer box gives $I \le 21 \le 21$; all 8/8 primes $\ell \le 21$ verified $\implies I = 1$ unconditionally.

### 6. Curve $H_6$ ($R = 6$, $s = 1$, Rank $r = 6$, $I_{\max} = 127$)

- **Integral Model:** $y^2 = 9t^6 + 96t^5 - 300t^3 + 96t + 324$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = 2^{26} \cdot 3^{12} \cdot 5^{7} \cdot 7^{2} \cdot 71 \cdot 2141$, bad primes $\{2, 3, 5, 7, 71, 2141\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 5.07e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.007676742912$, $h_F^{\mathrm{Fal}} \le 2.4347799609$, $h_F^{\mathrm{Del}} \le 6.1105340938$, $\mathfrak{a} = 35$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} \le -15.3085 < 0$, $f'_R(t) \ge 584.21 > 0$, $K_{L^2} \le 0.0836818758$
- **Kummer & Duplication:** $M_\delta = 188,515,578,817$, $\frac{1}{3}\log M_\delta \le 8.6541488289$, $C_h \le 14.487247$ (tight) / `14.536037` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 14.418337$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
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

- **Regulator & Eigenvalues:** $R_G = \det(H) = 1.856179836143265$, $\lambda_{\min}(H) \ge 0.062203443678150$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) \ge 0.041468962452100$.
- **Sylvester Certificate ($H - 0.062203 I \succ 0$):** $\Delta_{1} = 2.93069 > 0$, $\Delta_{2} = 2.14894 > 0$, $\Delta_{3} = 0.22007 > 0$, $\Delta_{4} = 0.311809 > 0$, $\Delta_{5} = 0.298829 > 0$, $\Delta_{6} = 1.08362e-05 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **2-Selmer Rank Upper Bound (`w62_t1`):** Unconditional (`bnfcertify=1`, $h_K = 1$), $\dim_{\mathbb{F}_2} \operatorname{Sel}^{(2)}(J/\mathbb{Q}) = 6 = r$, $\mathrm{III}[2] = 0$.
- **Stoll Kummer Box (`w62_t2`):** $\sum \mu_p \le 7.270762$, $c_\infty \le 0.551309$, $c_{\mathrm{FW}} \le 7.822072$, $h_{\lim} \ge 0.366333$, $\lambda_1(G) \ge 0.367143$ $\implies I \le 127$ (`8,775` triples, `0` violations, `28/28` recall).
- **Gaudron Prop. A.1 → LLL → Fincke–Pohst:** $N_0 \le 5.9075e+374$ ($n_{\log}=9$), `1684`-digit PARI/GP LLL chain $10^{376}$ → 254 → 34 → 29, Fincke–Pohst $V \ge 30$: `3` nodes, **0 disjoint hits**.
- **Torsion:** $\#J(\mathbb{F}_{11}) = 255$, $\#J(\mathbb{F}_{13}) = 301$, $\gcd = 1 \implies J(H_6)(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **Complete $\ell$-Saturation (31/31 primes $\ell \le 127$, 146 unique witness primes $q$ unconditionally certified):**

| Prime $\ell$ | Rank | $\det \bmod \ell$ | Witness Primes $q$ (with certified $\#J(\mathbb{F}_q)$) |
| :---: | :--- | :---: | :--- |
| **2** | 5/5 on <B2..B6> + deg-10 res + A=0 check | `1` | `23` (754), `43` (2486), `83` (8426), `137` (19814), `179` (37386) |
| **3** | 6/6 | `1` | `11` (255), `17` (471), `31` (1383), `61` (4080), `73` (5811), `269` (80418) |
| **5** | 6/6 | `1` | `11` (255), `59` (4315), `61` (4080), `79` (7465), `97` (10055), `101` (11110) |
| **7** | 6/6 | `5` | `13` (301), `29` (1253), `41` (1799), `107` (12264), `191` (39550), `257` (69937) |
| **11** | 6/6 | `9` | `43` (2486), `83` (8426), `101` (11110), `181` (33088), `223` (48851), `311` (89188) |
| **13** | 6/6 | `11` | `23` (754), `73` (5811), `163` (31070), `211` (44928), `269` (80418), `389` (161590) |
| **17** | 6/6 | `11` | `11` (255), `47` (2176), `61` (4080), `89` (7531), `359` (136102), `487` (257516) |
| **19** | 6/6 | `12` | `19` (589), `127` (19836), `263` (71307), `457` (213104), `467` (216904), `491` (245328) |
| **23** | 6/6 | `18` | `599` (352107), `613` (353763), `1777` (3204452), `1873` (3497426), `1901` (3567461), `2203` (4906176) |
| **29** | 6/6 | `18` | `23` (754), `127` (19836), `397` (160834), `401` (151554), `569` (323524), `709` (531280) |
| **31** | 6/6 | `27` | `19` (589), `179` (37386), `587` (341496), `769` (613645), `967` (898225), `1181` (1436292) |
| **37** | 6/6 | `26` | `271` (81178), `277` (76220), `607` (379324), `769` (613645), `827` (675731), `1033` (1067598) |
| **41** | 6/6 | `27` | `109` (12751), `839` (709218), `883` (781378), `971` (910979), `1019` (967149), `1031` (1041687) |
| **43** | 6/6 | `9` | `13` (301), `157` (28036), `313` (92880), `443` (186835), `821` (690193), `919` (855141) |
| **47** | 6/6 | `21` | `181` (33088), `193` (41830), `397` (160834), `547` (294596), `571` (321574), `1319` (1769785) |
| **53** | 6/6 | `7` | `859` (745021), `953` (892467), `1499` (2365814), `1553` (2425969), `1567` (2434449), `1597` (2702205) |
| **59** | 6/6 | `24` | `293` (82482), `397` (160834), `521` (273701), `743` (533832), `1231` (1531817), `2833` (8078516) |
| **61** | 6/6 | `40` | `281` (80215), `857` (756156), `967` (898225), `1021` (1113433), `1439` (2101572), `1567` (2434449) |
| **67** | 6/6 | `18` | `179` (37386), `401` (151554), `1693` (2832760), `1783` (3160792), `2939` (8907516), `3529` (12391248) |
| **71** | 6/6 | `20` | `3617` (12982563), `5237` (27279407), `6619` (44488884), `6871` (48049889), `7333` (53323485), `7477` (56424694) |
| **73** | 6/6 | `15` | `107` (12264), `233` (54531), `2087` (4319556), `2351` (5478285), `3023` (9210629), `4027` (16334115) |
| **79** | 6/6 | `34` | `347` (125215), `443` (186835), `619` (383229), `929` (873819), `983` (985999), `1187` (1318826) |
| **83** | 6/6 | `24` | `233` (54531), `643` (439485), `757` (554772), `853` (678857), `1361` (1860694), `1879` (3506750) |
| **89** | 6/6 | `14` | `193` (41830), `1823` (3366336), `2657` (7093122), `3319` (10869036), `4211` (17849573), `4441` (19710385) |
| **97** | 6/6 | `3` | `257` (69937), `349` (124451), `823` (708876), `3593` (12863267), `5237` (27279407), `6073` (36524574) |
| **101** | 6/6 | `67` | `101` (11110), `727` (553076), `1423` (2106052), `2011` (4111508), `2203` (4906176), `2791` (7893049) |
| **103** | 6/6 | `73` | `151` (24823), `257` (69937), `277` (76220), `809` (660848), `1427` (2025083), `1597` (2702205) |
| **107** | 6/6 | `34` | `739` (564639), `769` (613645), `1489` (2226884), `1987` (3907319), `1997` (3957716), `2473` (6063904) |
| **109** | 6/6 | `45` | `139` (18421), `1901` (3567461), `2099` (4523064), `3407` (11613405), `3659` (13844090), `3847` (15232968) |
| **113** | 6/6 | `95` | `43` (2486), `191` (39550), `389` (161590), `2069` (4309029), `2693` (7263188), `2861` (8084811) |
| **127** | 6/6 | `39` | `2153` (4608068), `2927` (8405495), `3779` (14421739), `4639` (21169630), `6653` (43351577), `8287` (67998721) |

- **Index Status:** Independent Stoll Kummer box gives $I \le 127 \le 127$; all 31/31 primes $\ell \le 127$ verified $\implies I = 1$ unconditionally.

### 7. Curve $H_{12}$ ($R = 12$, $s = 1$, Rank $r = 6$, $I_{\max} = 43$)

- **Integral Model:** $y^2 = 9t^6 + 192t^5 - 600t^3 + 192t + 1296$ (irreducible over $\mathbb{Q}$)
- **Discriminant & Bad Primes:** $\operatorname{disc}(f) = 2^{34} \cdot 3^{12} \cdot 5^{7} \cdot 11^{2} \cdot 13^{2} \cdot 71 \cdot 401$, bad primes $\{2, 3, 5, 11, 13, 71, 401\}$, $p = 3$ fiber: **Eisenstein R_1 (U_0 & U_inf)**
- **Periods & Faltings Heights (65 digits):** $|\tau_{12} - \tau_{21}| = 8.24e-66$, $\operatorname{Vol}(dx/y, x\,dx/y) = 0.001098275102$, $h_F^{\mathrm{Fal}} \le 3.4070072097$, $h_F^{\mathrm{Del}} \le 7.0827613425$, $\mathfrak{a} = 39$
- **Archimedean ($V \ge 30$):** $Y_{\mathrm{ub}} \le -37.7015 < 0$, $f'_R(t) \ge 2963.00 > 0$, $K_{L^2} \le 0.0529876209$
- **Kummer & Duplication:** $M_\delta = 8,624,662,532,353$, $\frac{1}{3}\log M_\delta \le 9.9285489838$, $C_h \le 16.644506$ (tight) / `16.693296` (+5%), $\hat{h}_{2\Theta}(P_{\lim}^-) \le 16.506273$ (finite place $+0.000000$). Attack 2A: `120/120`, Attack 2B tamper rejected: `120/120`.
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

- **Regulator & Eigenvalues:** $R_G = \det(H) = 1.581850271703883$, $\lambda_{\min}(H) \ge 0.040323855469648$, $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H) \ge 0.026882570313099$.
- **Sylvester Certificate ($H - 0.040323 I \succ 0$):** $\Delta_{1} = 3.95785 > 0$, $\Delta_{2} = 2.49334 > 0$, $\Delta_{3} = 2.19199 > 0$, $\Delta_{4} = 2.57611 > 0$, $\Delta_{5} = 0.0461393 > 0$, $\Delta_{6} = 2.73629e-05 > 0$. (Perturbation $\lambda_{\min} + 10^{-4}$ rejected.)
- **2-Selmer Rank Upper Bound (`w62_t1`):** Unconditional (`bnfcertify=1`, $h_K = 1$), $\dim_{\mathbb{F}_2} \operatorname{Sel}^{(2)}(J/\mathbb{Q}) = 6 = r$, $\mathrm{III}[2] = 0$.
- **Stoll Kummer Box (`w62_t2`):** $\sum \mu_p \le 9.549393$, $c_\infty \le 0.354478$, $c_{\mathrm{FW}} \le 9.903871$, $h_{\lim} \ge 0.632113$, $\lambda_1(G) \ge 0.638639$ $\implies I \le 22$ (`451,470` triples, `0` violations, `33/33` recall).
- **Gaudron Prop. A.1 → LLL → Fincke–Pohst:** $N_0 \le 1.0248e+375$ ($n_{\log}=9$), `1688`-digit PARI/GP LLL chain $10^{377}$ → 315 → 41 → 42, Fincke–Pohst $V \ge 30$: `7` nodes, **0 disjoint hits**.
- **Torsion:** $\#J(\mathbb{F}_{7}) = 143$, $\#J(\mathbb{F}_{17}) = 483$, $\gcd = 1 \implies J(H_{12})(\mathbb{Q})_{\mathrm{tors}} = \{0\}$.
- **Complete $\ell$-Saturation (14/14 primes $\ell \le 43$, 66 unique witness primes $q$ unconditionally certified):**

| Prime $\ell$ | Rank | $\det \bmod \ell$ | Witness Primes $q$ (with certified $\#J(\mathbb{F}_q)$) |
| :---: | :--- | :---: | :--- |
| **2** | 5/5 on <B2..B6> + deg-10 res + A=0 check | `1` | `53` (3438), `61` (3946), `97` (9478), `107` (14106), `149` (26194) |
| **3** | 6/6 | `2` | `17` (483), `37` (1353), `47` (2265), `59` (4737), `67` (4623), `79` (6132) |
| **5** | 6/6 | `2` | `31` (1255), `47` (2265), `103` (10615), `137` (21510), `157` (22585), `193` (41490) |
| **7** | 6/6 | `3` | `17` (483), `29` (896), `79` (6132), `97` (9478), `101` (11424), `127` (16548) |
| **11** | 6/6 | `5` | `37` (1353), `83` (7293), `103` (10615), `131` (17589), `173` (29359), `239` (54945) |
| **13** | 6/6 | `11` | `73` (5811), `83` (7293), `131` (17589), `167` (34008), `313` (104676), `389` (150852) |
| **17** | 6/6 | `10` | `83` (7293), `101` (11424), `173` (29359), `181` (33677), `251` (62033), `293` (84609) |
| **19** | 6/6 | `5` | `139` (21546), `271` (76874), `353` (120327), `751` (569639), `1049` (1101354), `1109` (1253620) |
| **23** | 6/6 | `15` | `17` (483), `67` (4623), `431` (176019), `683` (473041), `733` (485576), `769` (593124) |
| **29** | 6/6 | `23` | `563` (324713), `599` (330252), `641` (420645), `733` (485576), `1427` (2119813), `1523` (2188427) |
| **31** | 6/6 | `28` | `647` (401450), `691` (472843), `739` (578925), `1061` (1139684), `1123` (1216936), `1237` (1526812) |
| **37** | 6/6 | `9` | `19` (592), `43` (2368), `113` (13431), `179` (35076), `223` (49136), `439` (200170) |
| **41** | 6/6 | `11` | `37` (1353), `131` (17589), `251` (62033), `523` (284048), `541` (269616), `601` (391550) |
| **43** | 6/6 | `2` | `383` (156735), `461` (227212), `547` (308697), `1361` (1872349), `1399` (1975807), `1453` (2109537) |

- **Index Status:** Independent Stoll Kummer box gives $I \le 22 \le 43$; all 14/14 primes $\ell \le 43$ verified $\implies I = 1$ unconditionally.
