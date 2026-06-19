#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

require_system
bash ./validate_amoeba_inputs.sh

mkdir -p em nvt_smoke nvt npt

run_stage \
  --stage-name em \
  --xyz system/system.xyz \
  --parameters "${PARAMS[@]}" \
  --outdir em \
  --minimize \
  --steps 0 \
  --dt-fs 0.5 \
  --temperature "$TEMP" \
  --state-out state.xml

run_stage \
  --stage-name nvt_smoke \
  --xyz system/system.xyz \
  --parameters "${PARAMS[@]}" \
  --outdir nvt_smoke \
  --input-state em/state.xml \
  --plumed metad/plumed_printonly.dat \
  --steps "${SMOKE_STEPS:-20000}" \
  --dt-fs "${SMOKE_DT_FS:-0.5}" \
  --temperature "$TEMP" \
  --report-interval 500 \
  --trajectory-interval 2000 \
  --state-out state.xml

if [[ "${STOP_AFTER_SMOKE:-0}" == "1" ]]; then
  echo "STOP_AFTER_SMOKE=1 set; stopping after minimization + 10 ps NVT smoke test."
  exit 0
fi

run_stage \
  --stage-name nvt \
  --xyz system/system.xyz \
  --parameters "${PARAMS[@]}" \
  --outdir nvt \
  --input-state nvt_smoke/state.xml \
  --steps "${NVT_STEPS:-100000}" \
  --dt-fs "${DT_FS:-1.0}" \
  --temperature "$TEMP" \
  --state-out state.xml

run_stage \
  --stage-name npt \
  --xyz system/system.xyz \
  --parameters "${PARAMS[@]}" \
  --outdir npt \
  --input-state nvt/state.xml \
  --npt \
  --steps "${NPT_STEPS:-1000000}" \
  --dt-fs "${DT_FS:-1.0}" \
  --temperature "$TEMP" \
  --state-out state.xml
