# OpenMM AMOEBA Stage Metadata

- stage: wtmeta_extend200
- xyz: /home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/neutral/system/system.xyz
- parameters: /home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/neutral/system/final.key, /home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/neutral/system/amoeba_water.prm
- platform: OpenCL
- properties: {'Precision': 'mixed', 'DeviceIndex': '1'}
- steps: 49880000
- dt_fs: 1.0
- temperature_k: 300.0
- pressure_bar: NVT
- plumed: /home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/neutral/metad_extend200/plumed_wtmeta_restart.dat
- hydrogen_mass_amu: default
- reset_velocities: False
