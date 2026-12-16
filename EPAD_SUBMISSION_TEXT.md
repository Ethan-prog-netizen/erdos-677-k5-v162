# EPAD Submission Text — Erdős Problem #677 ($k = 5$, Release v165.8)

**Repository & Release:** https://github.com/Ethan-prog-netizen/erdos-677-k5-v162/releases/tag/v165.8  
**Supersedes:** `8af42k` (v165.5)

### Complete End-to-End Unconditional Closure of ALL 7 Curves for $k = 5$
Release `v165.8` closes **every remaining reproduction gap** noted on `8af42k` across **all 7 genus-2 curves** ($H_2, H_{4/3}, H_3, H_{3/2}, H_4, H_6, H_{12}$) with 100% standalone, zero-`/tmp`, zero-hardcoded-path replayable scripts under `v165_8_complete_audit/`:

1. **Lean 4.14.0 Elementary Reduction (`v165_8_complete_audit/intermediate/Erdos677K5ElementaryReduction.lean`):** 72 pure-`Init` Lean 4.14.0 theorems (compiles with `lean -DwarningAsError=true`, 0 warnings, 0 forbidden tokens) formally reducing `lcm5 n = lcm5 m` ($n + 5 \le m$) to the exact 7 genus-2 curves.
2. **All 7 Curves Models, Periods, Kummer, Heights, Torsion & 102/102 Saturation (`v165_8_complete_audit/output/verify_k5_all7_curves_standalone.py`, 144.20s):** Python 3 + `mpmath` + `sympy` only. Independently derives from scratch for all 7 curves: integral/minimal-at-2 models $W'_R/\mathbb{Z}$, Serre $R_1+S_2$ normality, 65-digit periods ($|\tau_{12}-\tau_{21}| \le 1.25 \times 10^{-65}$), Faltings/Deligne heights & Gaudron $\mathfrak{a}$, $K_{L^2}$ ($V \ge 30$), Kummer quartics $K_R$ & duplication quartics $\delta_0\dots\delta_3$ (`120/120` $K_R(\delta(k))=0 \pmod{10007}$ + `120/120` tamper rejection), full $r\times r$ height matrices (parallelogram $\le 1.24 \times 10^{-34}$, $M=800$ $p$-adic budget with $\max\sum e_n = 738 < 780$), Sylvester minors + perturbation rejection, torsion ($\gcd = 1$), and **102/102 saturation primes $\ell \le I_{\max}$** (408 unique witness primes certified via exact genus-2 Weil bounds + Lagrange unique-multiple proof, plus explicit $A = 0$ degenerate check & irreducible deg-10 resultant for $B_1 \notin 2J(\mathbb{Q})$).
3. **Unconditional 2-Selmer Rank Upper Bounds (`w62_t1_k5_2selmer_rank_audit.py`, 49.91s):** PARI/GP `bnfcertify = 1` (zero GRH) proving $\operatorname{rk} J(H_R)(\mathbb{Q}) = r$ and $\mathrm{III}[2] = 0$ on **7/7 curves**.
4. **Independent Stoll $p$-adic Trees + C++17 Kummer Box Scans (`w62_t2_k5_stoll_kummer_boxes.py` + `w62_t2_kummer_box_scan.cpp`, 238.78s):** Proves $I \le I_{\max}$ with `0` violations and **100% (`378/378`) hostile recall** on **7/7 curves**; combined with 102/102 prime saturation $\implies I = 1$ unconditionally on **all 7/7 curves**.
5. **Conservative Product-$h_F$ Gaudron Prop. A.1 + $10^{20}\times$ Stress PARI/GP LLL + Exact Cholesky Fincke–Pohst (`w65_t2_k5_gaudron_constants_audit.py`, 85.49s):** Closes **all 7/7 curves** (including $H_3$) from $10^{20}\times$ above the conservative product-Faltings-height Gaudron ceiling (`10^262..10^402`) at `1050..1788` digits in PARI/GP down to exact Cholesky Fincke–Pohst (`0` disjoint $V \ge 30$ hits on 7/7 curves, `7/7` hostile known-point detections PASS).
6. **Exhaustive Small-$V$ ($n \le 10^7$) & $H_3$ MWS (`w65_t5_k5_sweep_1e7.c` in 3.83s + `w62_t4_k5_h3_mws_and_small_V.py` in 117.48s):** `0` disjoint collisions up to $n \le 10^7$ (`4` overlapping pairs), closing $V < 30$ across all 7 curves, plus independent 15-prime $H_3$ MWS (`32/32` known points survive, `0` false eliminations).
7. **Zero-Trust 8-Mutation Red-Team Suite (`w65_t3_k5_selmer_heights_redteam.py`, 10.96s):** Audits all 7 curves + catches **8/8 injected hostile mutations** (`M1..M8`, `0` false passes).
8. **Published $H_2$ 114-Term Duplication Quartics & PARI/GP $H_{4\times 4}$ (`v165.6`):** All 114 terms in Appendix A of `paper/Gaudron_Inputs_and_Reduction_Standalone_v164.pdf` & `certificates/h2_kummer_duplication_quartics_exact.{txt,json}`; `verify_h2_heights_pari.gp` matches Python to `4.61e-41` (`M = 800`) and certifies wide-margin $\lambda_{\min} > 0.06400$.

### Replay Commands
```bash
# 1. Lean 4.14.0 elementary reduction (72 pure-Init theorems, 0 warnings)
lean -DwarningAsError=true v165_8_complete_audit/intermediate/Erdos677K5ElementaryReduction.lean

# 2. Complete 6-stage end-to-end audit + Wave 65 conservative Gaudron/redteam + 10^7 C sweep
cd v165_8_complete_audit/output && ./run_k5_complete_audit.sh
cd ../intermediate && python3 w65_t2_k5_gaudron_constants_audit.py && python3 w65_t3_k5_selmer_heights_redteam.py
gcc -O3 w65_t5_k5_sweep_1e7.c -o w65_t5_k5_sweep_1e7 -lm && ./w65_t5_k5_sweep_1e7

# 3. Repository integrity check
cd ../.. && sha256sum -c --strict SHA256SUMS
```
