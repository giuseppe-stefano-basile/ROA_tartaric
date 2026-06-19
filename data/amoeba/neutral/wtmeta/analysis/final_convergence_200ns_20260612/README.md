# Neutral AMOEBA WTMetaD 200 ns Analysis

This folder contains the neutral AMOEBA/OpenMM/PLUMED WTMetaD analysis after extending the run from the stitched 150 ns snapshot to 200 ns.

## Inputs

- Source run: `runs/amoeba_openmm_plumed_wtmeta/neutral/metad_extend200/`
- `COLVAR` time range: 1120.0-200000.0 ps, 198.88 ns of analyzed samples.
- HILLS files end at 200000 ps for `tau`, `gamma`, and `gamma_prime`.

## Main Result

- The HILLS FES minima are unchanged at practical precision relative to the 150 ns neutral analysis:
  - `tau`: trans-like near `-175.5 deg`
  - `gamma`: negative basin near `-115.5 deg`
  - `gamma_prime`: negative basin near `-116.5 deg`
- The reweighted density estimates are also effectively unchanged because the additional 150-200 ns frames carry very low normalized reweighting weight.
- Reweighting diagnostics: ESS 878.2 frames from 397,762 frames; top 1% weight mass 0.884.

## Caveat

The extension confirms the neutral FES basin identities, but it does not materially improve the neutral WTMetaD probability-density reliability. The density is still dominated by a small number of high-weight frames, so the basin-adjusted sampling remains the better source for neutral density shape when available.

## Files

- `fes/*_latest_fes.dat` and `fes/*_latest_fes.png`: 200 ns HILLS-based FES.
- `dihedrals_5deg/`: 5 deg COLVAR reweighted distributions with 1000 block-bootstrap replicates.
- `weight_diagnostics.csv` / `weight_diagnostics.json`: ESS and weight concentration diagnostics.
- `stitched_snapshot/`: copied 200 ns snapshot inputs used for this analysis.
