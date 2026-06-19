# Neutral AMOEBA/OpenMM vs OpenFF/OPC Results

This folder is the colleague-facing entry point for the neutral L-tartaric acid
comparison. It collects the final derived figures and tables only; raw
trajectories and full run provenance remain in `runs/` and in the source
comparison directories listed in `MANIFEST.md`.

## Main Message

- AMOEBA/OpenMM/PLUMED stabilizes the PDF/QM-compatible trans-like `tau`
  basin. The final 150 ns WTMetaD analysis gives `p(abs(tau)>=150 deg) =
  0.847` and `p(tau=-60 basin) = 0.003`.
- OpenFF/OPC instead remains dominated by the older classical `tau ~ -60 deg`
  basin. In the 80 ns refined OpenFF reference, `p(abs(tau)>=150 deg) = 0.142`
  and `p(tau=-60 basin) = 0.829`.
- AMOEBA also shifts `gamma` and `gamma_prime` away from the near-zero collapse
  seen in OpenFF/OPC, toward the off-center AMOEBA/PDF-like behavior.
- The local `beta_oh` torsions are the important caveat. OpenFF/OPC is more
  compact near zero, while AMOEBA remains broader in the WTMetaD and
  basin-sampling analyses.
- Basin sampling improves interpretability of the non-biased torsion
  distributions, but selected basins cover only 67.7% of WTMetaD probability and
  minor-basin retention is weak. These plots are good for internal comparison;
  publication-grade uncertainty would need better restrained basin sampling or
  more replicas.

## Methods Snapshot

- AMOEBA production: OpenMM + AMOEBA + openmm-plumed, OpenCL GPU platform,
  mutual polarization, WTMetaD biased on `tau`, `gamma`, and `gamma_prime`.
- Final AMOEBA WTMetaD analysis: 298001 COLVAR frames from 1120 to 150120 ps,
  149 ns effective duration, and 149000 kernels per biased CV.
- Reweighting: total log weight from the sum of `wt_tau.rbias`,
  `wt_gamma.rbias`, and `wt_gamma_prime.rbias`.
- AMOEBA reweighting diagnostics: ESS 878.2 from 298001 frames; top 1% of
  frames carry 84.8% of normalized weight.
- Basin-sampling campaign: 12 completed replicas, all marked `ok`, with
  180 ns total attempted basin sampling.
- OpenFF/OPC reference: refined neutral OpenFF Sage + OPC WTMetaD final
  convergence snapshot at 80 ns.

## Suggested Reading Order

1. `figures/openff80_amoeba_pdf_relevant_population_bars.png`
2. `figures/openff80_amoeba_reweighted_dihedral_density_overlays.png`
3. `shared_bin_comparison/openff_vs_amoeba_basin_adjusted_density_shared_bins.png`
4. `shared_bin_comparison/openff_vs_amoeba_basin_adjusted_fes_shared_bins.png`
5. `figures/amoeba_wtmetad_fes_convergence_to_latest.png`
6. `figures/amoeba_basin_sampling_combined_dihedral_distributions.png`
7. `tables/amoeba_basin_sampling_pdf_window_metrics.csv`
8. `tables/amoeba_basin_sampling_replica_quality.csv`

## Included Outputs

- `figures/`: final convergence, density, FES, population, and PDF-evidence
  plots.
- `tables/`: population metrics, state free energies, convergence metrics,
  reweighting diagnostics, basin-sampling histograms, and replica quality.
- `source_summaries/`: copied source READMEs and extracted PDF text evidence.
- `reference_pages/`: rendered PDF pages used as visual evidence.
- `shared_bin_comparison/`: OpenFF/OPC vs AMOEBA basin-adjusted distributions
  compared on the same 2.5 degree bin grid.
- `MANIFEST.md`: source-path mapping for every presented artifact.

## Caveats To Say Out Loud

- AMOEBA vs OpenFF is not a pure polarization ablation. The models differ in
  polarization, multipoles, valence and torsion parameters, water/ion treatment,
  and engine details.
- The final AMOEBA WTMetaD free-energy ordering is reasonably stable for the
  biased CVs, especially `tau`, but exact reweighted density heights are limited
  by the low ESS.
- The basin-sampling distributions should be treated as improved internal
  diagnostics, not final publication uncertainty, because minor-basin retention
  is low.
