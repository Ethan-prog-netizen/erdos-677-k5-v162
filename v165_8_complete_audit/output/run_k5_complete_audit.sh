#!/usr/bin/env bash
# ==============================================================================
# Erdős Problem #677 (k = 5, All 7 Genus-2 Curves) — Master Complete Audit Runner
# Chains all 6 independent, zero-/tmp-dependency verification stages with
# SHA-256 checksums and stage-by-stage PASS/FAIL summary.
# ==============================================================================
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
INTER_DIR="${BASE_DIR}/intermediate"
OUT_DIR="${BASE_DIR}/output"

STAGES=(
  "Stage 1: Standalone 7-Curve Models, Periods, Kummer, Heights, Torsion & 102/102 Saturation|${OUT_DIR}/verify_k5_all7_curves_standalone.py"
  "Stage 2: Unconditional (bnfcertify=1) 2-Selmer Rank Upper Bounds (7/7)|${INTER_DIR}/w62_t1_k5_2selmer_rank_audit.py"
  "Stage 3: Independent Stoll p-adic Trees + C++ Kummer Boxes (7/7, 378/378 Recall)|${INTER_DIR}/w62_t2_k5_stoll_kummer_boxes.py"
  "Stage 4: Gaudron Prop. A.1 + PARI/GP LLL + Fincke-Pohst (6 Curves)|${INTER_DIR}/w62_t3_k5_gaudron_lll_closure.py"
  "Stage 5: H_3 Gaudron-to-LLL-to-MWS/FP Seam Closure (950-digit PARI/GP)|${INTER_DIR}/w63_t1_h3_gaudron_lll_seam_closure.py"
  "Stage 6: Exhaustive Small-V (1 <= n <= 10^5) + H_3 15-Prime MWS (B=45.0)|${INTER_DIR}/w62_t4_k5_h3_mws_and_small_V.py"
)

echo "================================================================================"
echo "ERDOS #677 (k = 5, ALL 7 CURVES) — COMPLETE 6-STAGE INDEPENDENT AUDIT RUNNER"
echo "Base directory: ${BASE_DIR}"
echo "================================================================================"

echo ""
echo "--- SHA-256 Checksums of All 6 Verification Scripts ---"
for entry in "${STAGES[@]}"; do
  script_path="${entry#*|}"
  if [[ ! -f "${script_path}" ]]; then
    echo "MISSING SCRIPT: ${script_path}"
    exit 1
  fi
  sha256sum "${script_path}"
done
echo ""

declare -a RESULTS
declare -a TIMINGS
FAIL_COUNT=0
TOTAL_START=$(date +%s)

for entry in "${STAGES[@]}"; do
  label="${entry%%|*}"
  script_path="${entry#*|}"
  echo "================================================================================"
  echo "RUNNING ${label}"
  echo "Script: ${script_path}"
  echo "================================================================================"
  t0=$(date +%s)
  if python3 "${script_path}"; then
    status="PASS"
  else
    status="FAIL"
    FAIL_COUNT=$((FAIL_COUNT + 1))
  fi
  t1=$(date +%s)
  dt=$((t1 - t0))
  RESULTS+=("${status}|${label}|${dt}s")
  echo ">>> ${label}: ${status} (${dt}s)"
  echo ""
done

TOTAL_END=$(date +%s)
TOTAL_DT=$((TOTAL_END - TOTAL_START))

echo "================================================================================"
echo "SHA-256 CHECKSUMS OF GENERATED VERIFICATION REPORTS"
echo "================================================================================"
for rpt in \
  "${INTER_DIR}/k5_all7_curves_verified.json" \
  "${INTER_DIR}/w62_t1_k5_2selmer_report.json" \
  "${INTER_DIR}/w62_t2_k5_kummer_boxes_report.json" \
  "${INTER_DIR}/w62_t3_k5_gaudron_lll_report.json" \
  "${INTER_DIR}/w63_t1_h3_seam_report.json" \
  "${INTER_DIR}/w62_t4_k5_h3_mws_report.json" \
  "${OUT_DIR}/Erdos_677_All7_K5_Curves_And_Zone1_Referee_Fix.md"; do
  if [[ -f "${rpt}" ]]; then
    sha256sum "${rpt}"
  else
    echo "MISSING REPORT: ${rpt}"
    FAIL_COUNT=$((FAIL_COUNT + 1))
  fi
done

echo ""
echo "================================================================================"
echo "FINAL STAGE-BY-STAGE PASS/FAIL SUMMARY (Total Elapsed: ${TOTAL_DT}s)"
echo "================================================================================"
for row in "${RESULTS[@]}"; do
  st="${row%%|*}"
  rest="${row#*|}"
  lbl="${rest%%|*}"
  tm="${rest#*|}"
  printf "  [%-4s] %-78s (%s)\n" "${st}" "${lbl}" "${tm}"
done
echo "================================================================================"

if [[ "${FAIL_COUNT}" -eq 0 ]]; then
  echo "ALL 6/6 STAGES PASSED (0 FAILURES). EXIT=0"
  exit 0
else
  echo "AUDIT FAILED: ${FAIL_COUNT} STAGE(S) OR REPORT(S) FAILED. EXIT=1"
  exit 1
fi
