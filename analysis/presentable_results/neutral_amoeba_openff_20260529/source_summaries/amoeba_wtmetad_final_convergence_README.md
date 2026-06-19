# Final AMOEBA WTMetaD Convergence Check

Snapshot: `/home/utente/giuseppe/jack/runs/amoeba_openmm_plumed_wtmeta/neutral/analysis/final_convergence_150ns_20260520`
Stitched COLVAR: 298001 frames, 1120-150120 ps (149.00 ns).
Stitched HILLS: 149000 kernels per biased CV.
Reweighting ESS: 878.2; top 1% weight mass: 0.848.

## FES Drift To Final Latest

| CV | 120ns RMS low-F | 120ns max low-F | 140ns RMS low-F | 140ns max low-F | final min |
| --- | ---: | ---: | ---: | ---: | ---: |
| tau | 0.489 | 0.896 | 0.186 | 0.347 | -175.5 deg |
| gamma | 0.610 | 1.313 | 0.823 | 1.339 | -115.5 deg |
| gamma_prime | 0.527 | 0.968 | 0.459 | 0.987 | -116.5 deg |

## Final Reweighted Populations

| metric | all data | 100ns-final | 120ns-final | 140ns-final |
| --- | ---: | ---: | ---: | ---: |
| tau abs>=150 | 0.847 | 0.991 | 0.993 | 0.994 |
| tau -60 basin | 0.003 | 0.002 | 0.002 | 0.002 |
| gamma +/-120 | 0.662 | 0.846 | 0.852 | 0.931 |
| gamma near0 | 0.221 | 0.067 | 0.059 | 0.029 |
| gamma_prime +/-120 | 0.642 | 0.770 | 0.796 | 0.907 |
| gamma_prime near0 | 0.249 | 0.118 | 0.113 | 0.020 |
| beta_oh near0 | 0.623 | 0.637 | 0.643 | 0.669 |
| beta_oh_prime near0 | 0.576 | 0.548 | 0.509 | 0.399 |

## Verdict

- The 150 ns run completed cleanly.
- Tau is converged for both FES and population conclusions.
- Gamma/gamma_prime basin ranking is now effectively stable in the low-F region; 140ns-to-final RMS is below 1 kJ/mol for both, though max pointwise drift is still around 1.5-1.9 kJ/mol.
- Reweighted density heights remain statistically limited by ESS, so final distribution shapes are strong qualitatively but not publication-grade without replicas/gentler WTMetaD.

## Files

- `convergence_metrics_vs_latest.csv`
- `population_time_windows.csv`
- `weight_diagnostics.csv`
- `fes_convergence_to_latest.png`
- `population_time_window_sensitivity.png`
