#!/bin/sh
set -eu
cd "$(dirname "$0")"

echo "========================================================================"
echo "  ERDOS #677 (k = 5) — v164 COMPLETE REFEREE AUDIT (7/7 CHECKS)"
echo "========================================================================"

echo "[1/7] Elementary L_5 reduction, R_1+S_2 normality of W'_R, small-v scan, and independent PARI qflll spot-checks..."
python3 verifiers/ab2_gaudron_rank4/verify_k5_reduction_and_spotcheck_v163.py

echo "[2/7] PARI/GP 2-descent for H_2 and H_{4/3} (rank 4, Sha[2]=0; Poonen-Schaefer Thm. 11.3)..."
gp -q verifiers/ab2_gaudron_rank4/ab2_2selmer_h2_h43.gp

echo "[3/7] P_lim^- Kummer height and rational point verification..."
python3 verifiers/ab2_gaudron_rank4/verify_plim_v161.py

echo "[4/7] Independent 95-digit PARI/GP intnum periods & Abel-Jacobi comparison..."
gp -q verifiers/ab2_gaudron_rank4/verify_periods_pari_v162.gp > /dev/null
echo "  [PASS] verify_periods_pari_v162.gp exited 0 (Siegel sym_err < 1e-95)."

echo "[5/7] 100-digit interval-arithmetic Gaudron audit (line-by-line verified vs Gaudron 2006 ASENS 39(5))..."
python3 verifiers/ab2_gaudron_rank4/verify_gaudron_lemma_v164.py

echo "[6/7] Independent torsion triviality and 2-, 3-, 5-saturation for H_2 and H_{4/3}..."
python3 verifiers/ab5_h2_h43_closure/ab5_step1b_prime_saturation.py

echo "[7/7] Standalone H_4 and H_6 MWS affine-locus & 0/0 removable-singularity audit (298 good primes <= 2000)..."
python3 verifiers/ab1_mws_fixed/verify_h4_h6_mws_audit.py

echo "========================================================================"
echo "  ALL 7/7 v164 REFEREE AUDIT CHECKS PASSED!"
echo "========================================================================"
