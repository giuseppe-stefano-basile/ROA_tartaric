# Anion AMOEBA WTMetaD Production 150 ns Analysis

Final completed analysis for the anion AMOEBA/OpenMM/PLUMED WTMetaD run.

## Completion

- COLVAR frames: 300,001
- Production window: 1120.0-151120.0 ps, 150.00 ns
- `tau` HILLS: 150,000 kernels, 150.00 ns
- `gamma` HILLS: 150,000 kernels, 150.00 ns
- `gamma_prime` HILLS: 150,000 kernels, 150.00 ns
- Final restart/snapshot files: `metad/state.xml`, `metad/wtmeta_final.chk`, `metad/wtmeta_final.pdb`

## FES Convergence

| CV | 120 ns low-F RMS | 120 ns low-F max | 140 ns low-F RMS | 140 ns low-F max | final minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| `tau` | 0.330 | 0.704 | 0.152 | 0.266 | 62.7 deg |
| `gamma` | 0.404 | 0.811 | 0.146 | 0.285 | 23.6 deg |
| `gamma_prime` | 1.477 | 2.016 | 0.446 | 0.696 | -140.0 deg |

## Reweighted Density Diagnostics

- ESS: 12647.2 frames (4.22% of raw frames)
- Top 1% frame weight mass: 37.21%
- Top 5% frame weight mass: 82.69%
- Reweighting used beta times the sum of `wt_tau.rbias`, `wt_gamma.rbias`, and `wt_gamma_prime.rbias`.

## Final Reweighted Populations

- `tau`: plus-60/gplus population 0.999950; trans population 0.000045.
- `gamma`: +24-like population 0.485; -140-like population 0.515.
- `gamma_prime`: +24-like population 0.594; -140-like population 0.406.
- `alpha_oh`: gplus population 0.950.
- `alpha_oh_prime`: gplus population 0.959.

## Caveats

- The biased-CV FES is well behaved by the last 20-30 ns.
- `tau` and the OH torsion densities are stable enough for qualitative and semiquantitative comparison.
- `gamma` is nearly degenerate between +24-like and -140-like basins; small free-energy/population shifts can change which basin appears first.
- `gamma_prime` has a late-window population shift toward the -140-like basin, so report its density with the time-window caveat.

## Files

- `metad/*_fes.png` and `metad/*_fes_convergence.png`
- `dihedrals/colvar_reweighted_distributions.png`
- `dihedrals/colvar_dihedral_summary.csv`
- `dihedrals/colvar_dihedral_histograms.csv`
- `weight_diagnostics.csv` / `weight_diagnostics.json`
- `population_time_windows.csv`
- `fes_convergence_metrics_vs_final.csv`
- `fes_convergence_selected_metrics.csv`
- `fes_basin_minima.csv`
