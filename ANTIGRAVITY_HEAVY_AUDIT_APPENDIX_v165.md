# Independent Clean-Room Heavy C++20 Verification Appendix (v165)

**Audit Date:** December 13, 2026  
**Scope:** Independent clean-room compilation and execution of the heavy C++20 (GMP/MPFR/MPC) and Python/PARI/GP verifiers from `erdos-677-k5-v162` (`v164` tag), plus remediation of the 3 standalone packaging gaps in `v165`.

## 1. Independent Heavy Re-Run Summary (All Executed Verifiers: PASS)

| Component | Target | Runtime | Independent Result vs. Bundled Certificate |
| :--- | :--- | :---: | :--- |
| Fast Referee Audit | `SHA256SUMS` + 7/7 `run_v164_fixes_audit.sh` | `34.31 s` | **PASS** (0 mismatches) |
| $H_2$ 28,000d Richelot AGM + AJ | `ab5_step3_richelot_28k.cpp` | `12.11 s` | **PASS** — bit-for-bit canonical SHA-256 match (`af1a804b...`) |
| $H_{4/3}$ 28,000d Richelot AGM + AJ | `ab5_step3_richelot_28k.cpp` | `9.74 s` | **PASS** — bit-for-bit canonical SHA-256 match (`e5b4754b...`) |
| $H_2$ 6D Exact-GS LLL + 4D Box | `ab5_step3_lll_box.cpp` (`2 × 52.2M` pts) | `29.95 s` | **PASS** — 0 height-ellipsoid survivors |
| $H_{4/3}$ 6D Exact-GS LLL + 4D Box | `ab5_step3_lll_box.cpp` (`2 × 74.8M` pts) | `31.17 s` | **PASS** — 0 height-ellipsoid survivors |
| Stoll Index-1 + Step 3B | `ab5` Index-1 & hit/small-$v$ check | `19.97 s` | **PASS** ($I = 1$, 0 separated solutions) |
| $H_3$ Standalone MWS | 45/48/53-prime live sieve | `44.25 s` | **PASS** ($|S| = 0$, 48/48 primes 0 mismatches) |
| W4 60k & 100k Pure-Real AGM | `w4` pure-real AGM | `13.40 s` | **PASS** (residual $\le 2.02 \times 10^{-100238}$) |
| K20 $H_6$ 68,000d AJ + 8D Bareiss GS LLL | `k20` C++20 engine | `160.17 s` | **PASS** ($M_{\mathrm{new}} \le 750$, 100% minor/norm match; sole diff unimodular sign $\det(U)=-1$ vs $+1$) |
| K20 $H_{12}$ 68,000d AJ + 8D Bareiss GS LLL | `k20` C++20 engine | `128.55 s` | **PASS** — bit-for-bit canonical SHA-256 match (`0c076b3a...`, $M_{\mathrm{new}} \le 607$) |
| **$H_{12}$ Full 126,720-Parent MWS (`--full`)** | $B = 44{,}324{,}280$ | `1460.01 s` | **PASS** — exact 11-step count match `[4, 96, 2560, 126720, 2609280, 134389315, 198179825, 153962004, 41283289, 21301, 0]` + 151/151 good primes (0 mismatches) |
| Auxiliary Checks | `ab2`, $H_4/H_6$ 298-prime MWS, `ah3`, `w8` ($n \le 10^6$) | `46.5 s` | **PASS** (all checks green) |

## 2. Packaging Gaps Caught in `v164` and Patched in `v165`

1. **Bundled 39 previously external data inputs (`wave_v147/`, `wave_v149/`, `wave_v150/`, `wave_v151/`):**
   - `verifiers/w4_100k_engine/w4_richelot_aj_100k.cpp` previously aborted on unbundled `../../wave_v150/.../test_*_650d.json`. All 4 curves (`H_3_2`, `H_4`, `H_6`, `H_12`) now compile and run unmodified out of the box (verified live at 650d, `min_xcheck >= 900` digits on all 4 curves in `< 0.45 s` each).
   - `verifiers/w2_index1_ellipsoid/audit{1,4,5,6}_*.py`, `audit3b_h12_p11_p13_bellman.cpp`, `verifiers/w6_gaudron_audit/w6_audit_k17_gaudron06_v152.py`, and `verifiers/ab1_mws_fixed/{mws_h12_turbo_FIXED,rebuild_h12_good_primes}.cpp` now resolve all required JSON/TXT/TSV/HPP inputs locally inside the archive.
2. **Fixed missing `import os` & output-directory creation in `audit4`, `audit5`, `audit6` (and `audit1`):**
   - Added `import os` and `os.makedirs(OUT, exist_ok=True)` so all 5 Python audits (`audit1`, `audit4`, `audit5`, `audit6`, and `w6_audit_k17_gaudron06_v152.py`) execute cleanly from a fresh unzip with zero manual setup.
3. **Lean 4 companion file scope preserved:**
   - `verifiers/w8_smallv_million/Erdos677_k5_SmallV_Million_v152.lean` remains explicitly scoped as a static companion module (README Defect 4); the authoritative live verification for $n \le 10^6$ is `verifiers/w8_smallv_million/generate_and_verify_smallv_million_v152.py`.
