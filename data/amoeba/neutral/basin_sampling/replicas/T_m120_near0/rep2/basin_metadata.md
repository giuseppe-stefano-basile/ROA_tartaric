# OpenMM AMOEBA Stage Metadata

- stage: basin
- xyz: /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260525/neutral/system/system.xyz
- parameters: /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260525/neutral/system/final.key, /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260525/neutral/system/amoeba_water.prm
- platform: OpenCL
- properties: {'Precision': 'mixed', 'DeviceIndex': '0'}
- steps: 15000000
- dt_fs: 1.0
- temperature_k: 300.0
- pressure_bar: NVT
- plumed: /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260525/neutral/replicas/T_m120_near0/rep2/plumed_printonly.dat
- hydrogen_mass_amu: default
- reset_velocities: False
