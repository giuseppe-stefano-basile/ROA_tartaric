#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

SOLUTE_XYZ="${SOLUTE_XYZ:-$PROJECT_ROOT/amoeba_parameterization/anion/final.xyz}"
SOLUTE_KEY="${SOLUTE_KEY:-$PROJECT_ROOT/amoeba_parameterization/anion/final.key}"
SOURCE_PDB="${SOURCE_PDB:-/home/utente/giuseppe/jack/work/openff_sage_opc/anion/starting_box.pdb}"
WATER_PRM="${WATER_PRM:-/home/utente/Software/lammps/examples/amoeba/amoeba_water.prm}"
ION_PRM="${ION_PRM:-$PWD/system/amoeba_sodium_type900.prm}"
SODIUM_TYPE="${SODIUM_TYPE:-900}"

if [[ ! -f "$SOLUTE_XYZ" || ! -f "$SOLUTE_KEY" ]]; then
  echo "Missing Poltype2 output for anion: $SOLUTE_XYZ and/or $SOLUTE_KEY" >&2
  echo "Expected isolated solute charge before neutralizing ions: -2" >&2
  exit 2
fi

PARAMETER_ARGS=(--parameter "$SOLUTE_KEY" --parameter "$WATER_PRM")
if [[ "anion" == "anion" ]]; then
  PARAMETER_ARGS+=(--parameter "$ION_PRM")
fi
if [[ -n "${EXTRA_PARAMETERS:-}" ]]; then
  read -r -a EXTRA_PARAMETER_ARRAY <<< "$EXTRA_PARAMETERS"
  for parameter in "${EXTRA_PARAMETER_ARRAY[@]}"; do
    PARAMETER_ARGS+=(--parameter "$parameter")
  done
fi

"${PYTHON_CMD[@]}" "$BOX_BUILDER" \
  --species anion \
  --pdb "$SOURCE_PDB" \
  --solute-xyz "$SOLUTE_XYZ" \
  "${PARAMETER_ARGS[@]}" \
  --out system/system.xyz \
  --manifest system/parameters.txt \
  --sodium-type "$SODIUM_TYPE" \
  --copy-parameters

if [[ -f system/final.key ]]; then
  # Poltype can carry Zn-specific pair terms for carboxylate O atom types.
  # This solvated Na+ tartrate box has no Zn atom type, and OpenMM requires
  # referenced pair types to be defined even when unused.
  sed -i -E '/^[[:space:]]*(vdwpair|polpair)[[:space:]]+401[[:space:]]+361([[:space:]]|$)/d' system/final.key
fi

echo "Built system/system.xyz and system/parameters.txt"
