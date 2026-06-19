#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

ENV_NAME="${ENV_NAME:-amoeba-openmm-plumed}"
CONDA_EXE="${CONDA_EXE:-/home/utente/miniconda3/bin/conda}"
PLUMED="${PLUMED:-}"
TEMP="${TEMP:-300.0}"
WTMETA_DIR="${WTMETA_DIR:-metad}"
ANALYSIS_PREFIX="${ANALYSIS_PREFIX:-analysis}"
SUMHILLS_STRIDE="${SUMHILLS_STRIDE:-2500}"
DIHEDRAL_BOOTSTRAP="${DIHEDRAL_BOOTSTRAP:-1000}"
DIHEDRAL_BLOCK_PS="${DIHEDRAL_BLOCK_PS:-500}"
PROJECT_ROOT="$(cd ../../.. && pwd)"
PLOT_FES="${PLOT_FES:-$PROJECT_ROOT/scripts/plot_fes.py}"
COLVAR_ANALYZER="${COLVAR_ANALYZER:-$PROJECT_ROOT/scripts/analyze_refined_colvar.py}"
PYTHON_CMD=("$CONDA_EXE" run --no-capture-output -n "$ENV_NAME" python)
if [[ -n "$PLUMED" ]]; then
  read -r -a PLUMED_CMD <<< "$PLUMED"
else
  PLUMED_CMD=("$CONDA_EXE" run --no-capture-output -n "$ENV_NAME" plumed)
fi

mkdir -p "$ANALYSIS_PREFIX/metad" "$ANALYSIS_PREFIX/dihedrals"
KT="$("${PLUMED_CMD[@]}" kt --temp "$TEMP" | awk '{print $(NF-1)}')"

for cv in tau gamma gamma_prime; do
  hills="$WTMETA_DIR/HILLS_$cv"
  if [[ ! -f "$hills" ]]; then
    echo "Skipping $cv: missing $hills" >&2
    continue
  fi
  "${PLUMED_CMD[@]}" sum_hills --hills "$hills" \
    --outfile "$ANALYSIS_PREFIX/metad/${cv}_fes.dat" --mintozero --kt "$KT"
  "${PLUMED_CMD[@]}" sum_hills --hills "$hills" --stride "$SUMHILLS_STRIDE" \
    --outfile "$ANALYSIS_PREFIX/metad/${cv}_fes_stride.dat" --mintozero --kt "$KT"
  if [[ -f "$PLOT_FES" ]]; then
    "${PYTHON_CMD[@]}" "$PLOT_FES" "$ANALYSIS_PREFIX/metad/${cv}_fes.dat" \
      --stride-glob "$ANALYSIS_PREFIX/metad/${cv}_fes_stride.dat*.dat" \
      --out "$ANALYSIS_PREFIX/metad/${cv}_fes.png" \
      --convergence-out "$ANALYSIS_PREFIX/metad/${cv}_fes_convergence.png" \
      --title "Neutral AMOEBA WTMetaD $cv FES" \
      --xlabel "$cv (deg)"
  fi
done

if [[ -f "$COLVAR_ANALYZER" && -f "$WTMETA_DIR/COLVAR" ]]; then
  "${PYTHON_CMD[@]}" "$COLVAR_ANALYZER" "$WTMETA_DIR/COLVAR" \
    --outdir "$ANALYSIS_PREFIX/dihedrals" \
    --temperature "$TEMP" \
    --bootstrap "$DIHEDRAL_BOOTSTRAP" \
    --block-ps "$DIHEDRAL_BLOCK_PS" \
    --title "Neutral AMOEBA WTMetaD dihedral sampling"
fi
