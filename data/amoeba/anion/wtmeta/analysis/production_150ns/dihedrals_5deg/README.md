# Anion AMOEBA WTMetaD 5 Degree Dihedral Distributions

Source: `../../../metad/COLVAR`

This folder repeats the final anion WTMetaD COLVAR reweighting analysis with coarser histogram bins:

- Bin count: 72
- Range: -180 to 180 degrees
- Bin width: 5 degrees
- Bootstrap: 1000 block-bootstrap replicates
- Block length: 500 ps

The original 2.5 degree analysis was left untouched. The anion basin-sampling campaign did not complete, so this is based on the completed 150 ns WTMetaD trajectory.

Main plots:

- `colvar_reweighted_distributions.png`
- `colvar_sampled_distributions.png`
- `*_reweighted_fes.png`

