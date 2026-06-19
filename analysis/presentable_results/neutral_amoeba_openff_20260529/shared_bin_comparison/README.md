# OpenFF/OPC vs AMOEBA Shared-Bin Comparison

Sources:

- OpenFF: `runs/openff_sage_opc_refined_wtmeta/final_convergence_extend80/neutral/colvar_reweighting/colvar_dihedral_histograms.csv`
- AMOEBA: `runs/amoeba_basin_sampling_full_20260525/neutral/analysis/combined/combined_dihedral_histograms.csv`

Both inputs use the same 144 bin centers from -178.75 to 178.75 deg with
2.5 deg spacing. The script refuses to interpolate if bin centers differ, then
renormalizes each density so `sum(density * 2.5 deg) = 1`.

AMOEBA curve used here: `coverage_adjusted`, i.e. selected basin-sampling
densities for the 67.7% covered WTMetaD probability plus the residual 32.3%
retained from WTMetaD reweighting.

Outputs:

- `openff_vs_amoeba_basin_adjusted_density_shared_bins.png`
- `openff_vs_amoeba_basin_adjusted_fes_shared_bins.png`
- `shared_bin_histograms.csv`
- `shared_bin_population_metrics.csv`
- `normalization_checks.csv`

Caveat: this is the correct internal comparison for the current results, but
minor AMOEBA basin retention is weak, so local OH torsion peak heights remain
less reliable than the large tau/gamma/gamma_prime population shifts.
