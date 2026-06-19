# OpenMM AMOEBA + PLUMED WTMetaD: neutral

This directory is launch-ready after valid AMOEBA/TINKER inputs are present in
`system/`.

## Build The TINKER Box

After Poltype2 produces `amoeba_parameterization/neutral/final.xyz` and
`final.key`, build the solvated AMOEBA coordinate file:

```bash
ENV_NAME=amoeba-openmm-plumed bash build_system_from_poltype.sh
```

This reuses coordinates from:

```text
/home/utente/giuseppe/jack/work/openff_sage_opc/neutral/starting_box.pdb
```

Only coordinates are reused; OpenFF parameters are not reused.

## Validation And Launch

```bash
ENV_NAME=amoeba-openmm-plumed bash validate_amoeba_inputs.sh
STOP_AFTER_SMOKE=1 GPU_ID=auto ENV_NAME=amoeba-openmm-plumed bash launch_equil.sh
```

If the smoke test is stable:

```bash
GPU_ID=auto ENV_NAME=amoeba-openmm-plumed bash launch_equil.sh
GPU_ID=auto ENV_NAME=amoeba-openmm-plumed bash launch_pilot_wtmeta.sh
WTMETA_DIR=metad_pilot ANALYSIS_PREFIX=analysis/pilot ENV_NAME=amoeba-openmm-plumed bash analyze_wtmeta.sh
```

Production:

```bash
GPU_ID=auto ENV_NAME=amoeba-openmm-plumed bash launch_wtmeta.sh
ENV_NAME=amoeba-openmm-plumed bash analyze_wtmeta.sh
```
