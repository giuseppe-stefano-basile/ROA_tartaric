#!/usr/bin/env bash
set -euo pipefail

ROOT="/home/utente/giuseppe/jack"
RUN_DIR="$ROOT/runs/amoeba_openmm_plumed_wtmeta/anion"
PARAM_DIR="$ROOT/amoeba_parameterization/anion"
CONDA_EXE="${CONDA_EXE:-/home/utente/miniconda3/bin/conda}"
ENV_NAME="${ENV_NAME:-amoeba-openmm-plumed}"
POLTYPE_ENV="${POLTYPE_ENV:-poltype2-amoeba-pyscf}"
GPU_ID="${GPU_ID:-1}"
NTOMP="${NTOMP:-24}"
DT_FS="${DT_FS:-1.0}"
WTMETA_NS="${WTMETA_NS:-150}"
WTMETA_STEPS="${WTMETA_STEPS:-150000000}"
ANALYSIS_PREFIX="${ANALYSIS_PREFIX:-analysis/production_150ns}"
TINKERDIR="${TINKERDIR:-$ROOT/tools/tinker/source}"
POLTYPE="${POLTYPE:-$ROOT/tools/poltype2/PoltypeModules/poltype.py}"

export CONDA_EXE ENV_NAME GPU_ID NTOMP DT_FS
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-$NTOMP}"
export OPENMM_PLATFORM="${OPENMM_PLATFORM:-OpenCL}"
export PYTHONNOUSERSITE=1
unset PYTHONPATH

log_step() {
  echo
  echo "[$(date -Is)] $*"
}

require_file() {
  local path="$1"
  if [[ ! -s "$path" ]]; then
    echo "Required file is missing or empty: $path" >&2
    exit 2
  fi
}

log_step "Anion AMOEBA/OpenMM/PLUMED 150 ns campaign starting"
echo "ROOT=$ROOT"
echo "RUN_DIR=$RUN_DIR"
echo "PARAM_DIR=$PARAM_DIR"
echo "ENV_NAME=$ENV_NAME"
echo "POLTYPE_ENV=$POLTYPE_ENV"
echo "GPU_ID=$GPU_ID"
echo "OPENMM_PLATFORM=$OPENMM_PLATFORM"
echo "DT_FS=$DT_FS"
echo "WTMETA_NS=$WTMETA_NS"
echo "WTMETA_STEPS=$WTMETA_STEPS"

if command -v nvidia-smi >/dev/null 2>&1; then
  log_step "GPU status"
  nvidia-smi --query-gpu=index,name,utilization.gpu,memory.used,memory.total --format=csv,noheader,nounits || true
fi

if [[ ! -s "$PARAM_DIR/final.xyz" || ! -s "$PARAM_DIR/final.key" ]]; then
  log_step "Missing anion final.xyz/final.key; launching Poltype2 AMOEBA parameterization"
  cd "$PARAM_DIR"
  export TINKERDIR
  export PATH="$TINKERDIR:$PATH"
  mkdir -p "$PARAM_DIR/scratch"
  export PSI_SCRATCH="${PSI_SCRATCH:-$PARAM_DIR/scratch}"
  "$CONDA_EXE" run --no-capture-output -n "$POLTYPE_ENV" python "$POLTYPE"
else
  log_step "Found existing anion Poltype2 outputs"
fi

require_file "$PARAM_DIR/final.xyz"
require_file "$PARAM_DIR/final.key"

cd "$RUN_DIR"
if [[ ! -s system/system.xyz || ! -s system/parameters.txt ]]; then
  log_step "Building solvated anion AMOEBA/TINKER box"
  ENV_NAME="$ENV_NAME" GPU_ID="$GPU_ID" bash build_system_from_poltype.sh
else
  log_step "Found existing system/system.xyz and system/parameters.txt"
fi

log_step "Validating anion AMOEBA inputs"
ENV_NAME="$ENV_NAME" GPU_ID="$GPU_ID" bash validate_amoeba_inputs.sh

if [[ ! -s npt/state.xml ]]; then
  log_step "Running minimization, 10 ps print-only smoke, 100 ps NVT, and 1 ns NPT"
  ENV_NAME="$ENV_NAME" GPU_ID="$GPU_ID" DT_FS="$DT_FS" bash launch_equil.sh
else
  log_step "Found existing npt/state.xml; reusing equilibrated state"
fi

require_file npt/state.xml

log_step "Launching ${WTMETA_NS} ns well-tempered MetaD production"
ENV_NAME="$ENV_NAME" GPU_ID="$GPU_ID" DT_FS="$DT_FS" WTMETA_STEPS="$WTMETA_STEPS" bash launch_wtmeta.sh

log_step "WTMetaD finished; running standard analysis"
ENV_NAME="$ENV_NAME" WTMETA_DIR=metad ANALYSIS_PREFIX="$ANALYSIS_PREFIX" bash analyze_wtmeta.sh

log_step "Anion 150 ns campaign completed"
