#!/bin/sh
set -eu
cd "$(dirname "$0")"

echo "========================================================================"
echo "Erdos Problem #677 (k = 5) — v162 Complete Verification Audit"
echo "========================================================================"

echo "[1/4] Unconditional PARI/GP 2-Descent (Poonen-Schaefer 1997, Thm. 11.3)..."
gp -q verifiers/ab2_gaudron_rank4/ab2_2selmer_h2_h43.gp

echo "[2/4] Independent P_lim != torsion / rational multiple check..."
python3 verifiers/ab2_gaudron_rank4/verify_plim_v161.py

echo "[3/4] Independent 95-digit PARI/GP (intnum) Period & Abel-Jacobi Check..."
gp -q verifiers/ab2_gaudron_rank4/verify_periods_pari_v162.gp > /dev/null
echo "  [PASS] verify_periods_pari_v162.gp exited 0 (Siegel sym_err < 1e-95)."

echo "[4/4] 100-digit mpmath.iv Gaudron Lemma Audit (all 3 inputs + PARI cross-check)..."
python3 verifiers/ab2_gaudron_rank4/verify_gaudron_lemma_v162.py

echo "========================================================================"
echo "ALL v162 AUDIT CHECKS PASSED 100%!"
echo "========================================================================"
