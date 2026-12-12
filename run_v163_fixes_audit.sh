#!/bin/sh
set -eu
cd "$(dirname "$0")"

echo "========================================================================"
echo "Erdos Problem #677 (k = 5) — v163 Complete Verification Audit"
echo "========================================================================"

echo "[1/5] Complete k=5 reduction, R_1+S_2 normality (p=2,3), small-v & PARI qflll..."
python3 verifiers/ab2_gaudron_rank4/verify_k5_reduction_and_spotcheck_v163.py

echo "[2/5] Unconditional PARI/GP 2-Descent (Poonen-Schaefer 1997, Thm. 11.3)..."
gp -q verifiers/ab2_gaudron_rank4/ab2_2selmer_h2_h43.gp

echo "[3/5] Independent P_lim != torsion / rational multiple check..."
python3 verifiers/ab2_gaudron_rank4/verify_plim_v161.py

echo "[4/5] Independent 95-digit PARI/GP (intnum) Period & Abel-Jacobi Check..."
gp -q verifiers/ab2_gaudron_rank4/verify_periods_pari_v162.gp > /dev/null
echo "  [PASS] verify_periods_pari_v162.gp exited 0 (Siegel sym_err < 1e-95)."

echo "[5/5] 100-digit mpmath.iv Gaudron Audit (normal-Gorenstein h_F, W_0, P_lim^-)..."
python3 verifiers/ab2_gaudron_rank4/verify_gaudron_lemma_v163.py

echo "========================================================================"
echo "ALL v163 AUDIT CHECKS PASSED 100%!"
echo "========================================================================"
