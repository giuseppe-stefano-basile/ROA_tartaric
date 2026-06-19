#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ENV_NAME="${ENV_NAME:-amoeba-openmm-plumed}"
CONDA_EXE="${CONDA_EXE:-/home/utente/miniconda3/bin/conda}"
"$CONDA_EXE" run --no-capture-output -n "$ENV_NAME" python ../../..//scripts/analyze_amoeba_basin_sampling_anion.py . --out analysis/combined
