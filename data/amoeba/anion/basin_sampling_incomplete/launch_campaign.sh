#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

GPU0="${GPU0:-1}"
GPU1="${GPU1:-1}"
ENV_NAME="${ENV_NAME:-amoeba-openmm-plumed}"
PARALLEL_REPLICAS="${PARALLEL_REPLICAS:-1}"
mkdir -p logs

jobs=(
  "P60_p24_p24 1 $GPU0"
  "P60_p24_p24 2 $GPU1"
  "P60_p24_p24 3 $GPU0"
  "P60_p24_m140 1 $GPU1"
  "P60_p24_m140 2 $GPU0"
  "P60_p24_m140 3 $GPU1"
  "P60_m140_p24 1 $GPU0"
  "P60_m140_p24 2 $GPU1"
  "P60_m140_p24 3 $GPU0"
  "P60_m140_m140 1 $GPU1"
  "P60_m140_m140 2 $GPU0"
  "P60_m140_m140 3 $GPU1"
)

for ((i=0; i<${#jobs[@]}; i+=PARALLEL_REPLICAS)); do
  pids=()
  for ((offset=0; offset<PARALLEL_REPLICAS; offset++)); do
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
