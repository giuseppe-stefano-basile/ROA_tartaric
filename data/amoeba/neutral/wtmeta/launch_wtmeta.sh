#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

require_system
INPUT_STATE="${INPUT_STATE:-npt/state.xml}"
if [[ ! -f "$INPUT_STATE" ]]; then
  echo "Missing input state $INPUT_STATE. Run launch_equil.sh first." >&2
  exit 2
fi

mkdir -p metad
PLUMED_SRC="metad/plumed_wtmeta.dat"
PLUMED_DST="metad/plumed_wtmeta.dat"
if [[ "$PLUMED_SRC" != "$PLUMED_DST" ]]; then
  cp "$PLUMED_SRC" "$PLUMED_DST"
fi

run_stage \
  --stage-name wtmeta \
  --xyz system/system.xyz \
  --parameters "${PARAMS[@]}" \
  --outdir metad \
  --input-state "$INPUT_STATE" \
  --plumed "$PLUMED_DST" \
  --steps "${WTMETA_STEPS:-50000000}" \
  --dt-fs "${DT_FS:-1.0}" \
  --temperature "$TEMP" \
  --state-out state.xml
