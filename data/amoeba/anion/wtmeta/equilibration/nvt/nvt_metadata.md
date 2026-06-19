# OpenMM AMOEBA Stage Metadata

- stage: nvt
- xyz: /home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/anion/system/system.xyz
- parameters: /home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/anion/system/final.key, /home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/anion/system/amoeba_water.prm, /home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/anion/system/amoeba_sodium_type900.prm
- platform: OpenCL
- properties: {'Precision': 'mixed', 'DeviceIndex': '1'}
- steps: 100000
- dt_fs: 1.0
- temperature_k: 300.0
- pressure_bar: NVT
- plumed: none
- hydrogen_mass_amu: default
- reset_velocities: False
