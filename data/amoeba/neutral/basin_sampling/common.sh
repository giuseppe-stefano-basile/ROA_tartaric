#!/usr/bin/env bash
set -euo pipefail

SPECIES="neutral"
ENV_NAME="${ENV_NAME:-amoeba-openmm-plumed}"
CONDA_EXE="${CONDA_EXE:-/home/utente/miniconda3/bin/conda}"
GPU_ID="${GPU_ID:-1}"
OPENMM_DEVICE_INDEX="${OPENMM_DEVICE_INDEX:-0}"
OPENMM_PLATFORM="${OPENMM_PLATFORM:-OpenCL}"
TEMP="${TEMP:-300.0}"
NTOMP="${NTOMP:-24}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-$NTOMP}"
export OPENMM_PLATFORM
unset PYTHONPATH
export PYTHONNOUSERSITE=1

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
RUNNER="${RUNNER:-$PROJECT_ROOT/scripts/run_openmm_amoeba_plumed.py}"
CHECKER="${CHECKER:-$PROJECT_ROOT/scripts/check_amoeba_openmm_inputs.py}"
BOX_BUILDER="${BOX_BUILDER:-$PROJECT_ROOT/scripts/build_amoeba_tinker_box.py}"
PYTHON_CMD=("$CONDA_EXE" run --no-capture-output -n "$ENV_NAME" python)

pick_gpu() {
  if command -v nvidia-smi >/dev/null 2>&1; then
    nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader,nounits \
      | awk -F, '{gsub(/ /,"",$1); gsub(/ /,"",$2); gsub(/ /,"",$3); print $1, $2, $3}' \
      | sort -k3,3n -k2,2n \
      | awk 'NR==1 {print $1}'
  fi
}

select_gpu() {
  local selected="$GPU_ID"
  if [[ "$selected" == "auto" ]]; then
    selected="$(pick_gpu || true)"
  fi
  if [[ -n "$selected" ]]; then
    if [[ "$OPENMM_PLATFORM" == "OpenCL" ]]; then
      unset CUDA_VISIBLE_DEVICES
      export OPENMM_DEVICE_INDEX="$selected"
    else
      export CUDA_VISIBLE_DEVICES="$selected"
      export OPENMM_DEVICE_INDEX="${OPENMM_DEVICE_INDEX:-0}"
    fi
  fi
  export OPENMM_DEVICE_INDEX
}

load_parameters() {
  if [[ ! -f system/parameters.txt ]]; then
    echo "Missing system/parameters.txt. Build/import AMOEBA TINKER inputs first." >&2
    exit 2
  fi
  mapfile -t PARAMS < <(grep -vE '^\s*(#|$)' system/parameters.txt)
  if [[ "${#PARAMS[@]}" -eq 0 ]]; then
    echo "system/parameters.txt contains no parameter files." >&2
    exit 2
  fi
}

require_system() {
  if [[ ! -f system/system.xyz ]]; then
    echo "Missing system/system.xyz. See system/README.md." >&2
    exit 2
  fi
  load_parameters
}

run_stage() {
  select_gpu
  "${PYTHON_CMD[@]}" "$RUNNER" "$@"
}
