# OpenMM AMOEBA Stage Metadata

- stage: basin
- xyz: /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260604/anion/system/system.xyz
- parameters: /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260604/anion/system/final.key, /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260604/anion/system/amoeba_water.prm, /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260604/anion/system/amoeba_sodium_type900.prm
- platform: OpenCL
- properties: {'Precision': 'mixed', 'DeviceIndex': '1'}
- steps: 15000000
- dt_fs: 1.0
- temperature_k: 300.0
- pressure_bar: NVT
- plumed: /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260604/anion/replicas/P60_p24_p24/rep1/plumed_printonly.dat
- hydrogen_mass_amu: default
- reset_velocities: False
