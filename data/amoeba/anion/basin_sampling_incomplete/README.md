# Anion AMOEBA Basin-Sampling Full Campaign

Purpose: improve probability-density estimates for the anion monitored dihedrals by running unbiased AMOEBA replicas inside the major slow-CV basins identified from the final 150 ns WTMetaD FES.

- Basins: 4
- Replicas per basin: 3
- Length per replica: 15 ns
- Total planned sampling: 180 ns
- Covered WTMetaD population: 1.000

Launch:

```bash
cd /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260604/anion
GPU0=1 GPU1=1 PARALLEL_REPLICAS=1 bash launch_nohup.sh
```

Analyze after completion:

```bash
cd /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260604/anion
bash analyze_campaign.sh
```
