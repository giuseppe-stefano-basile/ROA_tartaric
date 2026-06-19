#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

require_system
BASIN="${BASIN:?Set BASIN, e.g. T_m120_m120}"
REP="${REP:?Set REP, e.g. 1}"
REPLICA_DIR="replicas/${BASIN}/rep${REP}"
INPUT_STATE="seeds/${BASIN}/rep${REP}/state.xml"
PLUMED_FILE="${REPLICA_DIR}/plumed_printonly.dat"
if [[ ! -f "$INPUT_STATE" ]]; then
  echo "Missing $INPUT_STATE" >&2
  exit 2
fi
mkdir -p "$REPLICA_DIR"
cp plumed/plumed_printonly.dat "$PLUMED_FILE"

run_stage \
  --stage-name basin \
  --xyz system/system.xyz \
  --parameters "${PARAMS[@]}" \
  --outdir "$REPLICA_DIR" \
  --input-state "$INPUT_STATE" \
  --plumed "$PLUMED_FILE" \
  --steps "${BASIN_STEPS:-15000000}" \
  --dt-fs "${DT_FS:-1.0}" \
  --temperature "$TEMP" \
  --state-out state.xml \
  --report-interval "${REPORT_INTERVAL:-1000}" \
  --trajectory-interval "${TRAJECTORY_INTERVAL:-5000}" \
  --checkpoint-interval "${CHECKPOINT_INTERVAL:-5000}"
