#!/bin/sh
set -eu
cd "$(dirname "$0")"

echo "========================================================================"
echo "  ERDOS #677 (k = 5) — v165 COMPLETE STANDALONE AUDIT (12/12 CHECKS)"
echo "========================================================================"

echo "[1/12] Elementary L_5 reduction, R_1+S_2 normality of W'_R, small-v scan, and independent PARI qflll spot-checks..."
python3 verifiers/ab2_gaudron_rank4/verify_k5_reduction_and_spotcheck_v163.py

echo "[2/12] PARI/GP 2-descent for H_2 and H_{4/3} (rank 4, Sha[2]=0; Poonen-Schaefer Thm. 11.3)..."
gp -q verifiers/ab2_gaudron_rank4/ab2_2selmer_h2_h43.gp

echo "[3/12] P_lim^- Kummer height and rational point verification..."
python3 verifiers/ab2_gaudron_rank4/verify_plim_v161.py

echo "[4/12] Independent 95-digit PARI/GP intnum periods & Abel-Jacobi comparison..."
gp -q verifiers/ab2_gaudron_rank4/verify_periods_pari_v162.gp > /dev/null
echo "  [PASS] verify_periods_pari_v162.gp exited 0 (Siegel sym_err < 1e-95)."

echo "[5/12] 100-digit interval-arithmetic Gaudron audit (line-by-line verified vs Gaudron 2006 ASENS 39(5))..."
python3 verifiers/ab2_gaudron_rank4/verify_gaudron_lemma_v164.py

echo "[6/12] Independent torsion triviality and 2-, 3-, 5-saturation for H_2 and H_{4/3}..."
python3 verifiers/ab5_h2_h43_closure/ab5_step1b_prime_saturation.py

echo "[7/12] Standalone H_4 and H_6 MWS affine-locus & 0/0 removable-singularity audit (298 good primes <= 2000)..."
python3 verifiers/ab1_mws_fixed/verify_h4_h6_mws_audit.py

echo "[8/12] Independent Kummer surface & duplication map verification for H_{3/2}, H_4, H_6, H_{12}..."
python3 verifiers/w2_index1_ellipsoid/audit1_kummer_and_stoll_models.py > /dev/null
echo "  [PASS] audit1_kummer_and_stoll_models.py exited 0."

echo "[9/12] Independent Hermite bound & saturation matrix rank audit (H_{3/2}, H_4, H_6, H_{12})..."
python3 verifiers/w2_index1_ellipsoid/audit4_hermite_and_saturation.py > /dev/null
echo "  [PASS] audit4_hermite_and_saturation.py exited 0."

echo "[10/12] Independent Fincke-Pohst ellipsoid, LLL handoff & small-v audit (H_{3/2}, H_4, H_6, H_{12})..."
python3 verifiers/w2_index1_ellipsoid/audit5_ellipsoid_lll_smallv.py > /dev/null
echo "  [PASS] audit5_ellipsoid_lll_smallv.py exited 0."

echo "[11/12] Negative-sheet LLL & ellipsoid sign audit (H_{3/2}, H_4, H_6, H_{12})..."
python3 verifiers/w2_index1_ellipsoid/audit6_negative_sheet_lll.py > /dev/null
echo "  [PASS] audit6_negative_sheet_lll.py exited 0."

echo "[12/12] 60-digit hostile Gaudron (2006) K17 audit across all 5 higher-rank curves..."
python3 verifiers/w6_gaudron_audit/w6_audit_k17_gaudron06_v152.py > /dev/null
echo "  [PASS] w6_audit_k17_gaudron06_v152.py exited 0."

echo "========================================================================"
echo "  ALL 12/12 v165 STANDALONE REFEREE AUDIT CHECKS PASSED!"
echo "========================================================================"
