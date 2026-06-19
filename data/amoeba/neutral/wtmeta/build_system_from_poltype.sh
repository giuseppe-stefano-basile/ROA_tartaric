#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

SOLUTE_XYZ="${SOLUTE_XYZ:-$PROJECT_ROOT/amoeba_parameterization/neutral/final.xyz}"
SOLUTE_KEY="${SOLUTE_KEY:-$PROJECT_ROOT/amoeba_parameterization/neutral/final.key}"
SOURCE_PDB="${SOURCE_PDB:-/home/utente/giuseppe/jack/work/openff_sage_opc/neutral/starting_box.pdb}"
WATER_PRM="${WATER_PRM:-/home/utente/Software/lammps/examples/amoeba/amoeba_water.prm}"
ION_PRM="${ION_PRM:-/home/utente/Software/lammps/examples/amoeba/amoeba_ubiquitin.prm}"

if [[ ! -f "$SOLUTE_XYZ" || ! -f "$SOLUTE_KEY" ]]; then
  echo "Missing Poltype2 output for neutral: $SOLUTE_XYZ and/or $SOLUTE_KEY" >&2
  echo "Expected isolated solute charge before neutralizing ions: 0" >&2
  exit 2
fi

PARAMETER_ARGS=(--parameter "$SOLUTE_KEY" --parameter "$WATER_PRM")
if [[ "neutral" == "anion" ]]; then
  PARAMETER_ARGS+=(--parameter "$ION_PRM")
fi
if [[ -n "${EXTRA_PARAMETERS:-}" ]]; then
  read -r -a EXTRA_PARAMETER_ARRAY <<< "$EXTRA_PARAMETERS"
  for parameter in "${EXTRA_PARAMETER_ARRAY[@]}"; do
    PARAMETER_ARGS+=(--parameter "$parameter")
  done
fi

"${PYTHON_CMD[@]}" "$BOX_BUILDER" \
  --species neutral \
  --pdb "$SOURCE_PDB" \
  --solute-xyz "$SOLUTE_XYZ" \
  "${PARAMETER_ARGS[@]}" \
  --out system/system.xyz \
  --manifest system/parameters.txt \
  --copy-parameters

echo "Built system/system.xyz and system/parameters.txt"
