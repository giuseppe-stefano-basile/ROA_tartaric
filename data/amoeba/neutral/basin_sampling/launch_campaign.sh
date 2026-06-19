#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

GPU0="${GPU0:-0}"
GPU1="${GPU1:-1}"
ENV_NAME="${ENV_NAME:-amoeba-openmm-plumed}"
mkdir -p logs

jobs=(
  "T_m120_m120 1 $GPU0" "T_m120_m120 2 $GPU1"
  "T_m120_m120 3 $GPU0" "T_m120_near0 1 $GPU1"
  "T_m120_near0 2 $GPU0" "T_m120_near0 3 $GPU1"
  "T_m120_p60 1 $GPU0" "T_m120_p60 2 $GPU1"
  "T_m120_p60 3 $GPU0" "T_near0_m120 1 $GPU1"
  "T_near0_m120 2 $GPU0" "T_near0_m120 3 $GPU1"
)

for ((i=0; i<${#jobs[@]}; i+=2)); do
  pids=()
  for offset in 0 1; do
    index=$((i + offset))
    if (( index >= ${#jobs[@]} )); then
      continue
    fi
    read -r basin rep gpu <<< "${jobs[$index]}"
    log="logs/${basin}_rep${rep}.log"
    echo "Launching $basin rep$rep on GPU $gpu at $(date -Is)" | tee -a logs/campaign.log
    (
      GPU_ID="$gpu" OPENMM_DEVICE_INDEX="$gpu" ENV_NAME="$ENV_NAME" BASIN="$basin" REP="$rep" bash ./run_replica.sh
    ) > "$log" 2>&1 &
    pids+=("$!")
  done
  for pid in "${pids[@]}"; do
    wait "$pid"
  done
done

echo "Campaign completed at $(date -Is)" | tee -a logs/campaign.log
