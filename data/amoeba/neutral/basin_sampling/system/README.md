# AMOEBA/TINKER System Files: neutral

Expected files:

- `system.xyz`: TINKER XYZ with periodic box line.
- `parameters.txt`: one AMOEBA `.key`/`.prm` path per line.

The simplest route is:

```bash
cd /home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/neutral
ENV_NAME=amoeba-openmm-plumed bash build_system_from_poltype.sh
```

The builder assumes Poltype2 solute atom order matches `config/dihedrals.json`.
If Poltype2 reorders atoms, regenerate or manually remap before building.
