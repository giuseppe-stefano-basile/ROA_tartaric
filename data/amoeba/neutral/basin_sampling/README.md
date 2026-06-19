# AMOEBA Basin-Sampling Full Campaign

Purpose: improve probability-density estimates for monitored dihedrals by running unbiased AMOEBA replicas inside the major slow-CV basins identified from the converged WTMetaD FES.

- Basins: 4
- Replicas per basin: 3
- Length per replica: 15 ns
- Total planned sampling: 180 ns
- Covered WTMetaD population: 0.677

Launch:

```bash
cd /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260525/neutral
GPU0=0 GPU1=1 bash launch_nohup.sh
```

Analyze after completion:

```bash
cd /home/utente/giuseppe/jack/runs/amoeba_basin_sampling_full_20260525/neutral
bash analyze_campaign.sh
```
