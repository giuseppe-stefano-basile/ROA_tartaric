# Periodic Neutral-vs-Anion AMOEBA Biased-Angle Comparison

This folder compares neutral and anion AMOEBA WTMetaD results for the biased dihedrals `tau`, `gamma`, and `gamma_prime`.
All metrics and plots treat the angles as periodic variables, so `-180` and `+180` degrees are adjacent.

Neutral uses the extended 200 ns WTMetaD analysis at `runs/amoeba_openmm_plumed_wtmeta/neutral/analysis/final_convergence_200ns_20260612/`.
Anion uses the completed 150 ns WTMetaD analysis at `runs/amoeba_openmm_plumed_wtmeta/anion/analysis/production_150ns/`.

## Main Conclusion

- `tau` is not comparable between charge states: neutral is trans-like near `+/-180 deg`, while anion is near `+60 deg`. Periodic wrapping does not remove this difference.
- `gamma` is partly comparable only at basin level: neutral favors the negative `-120/-140` side, while anion is nearly split between `+24`-like and `-140`-like basins.
- `gamma_prime` is closer than `tau` but still charge-state dependent: neutral is near `-116 deg`; anion HILLS FES favors about `-140 deg`, while the reweighted density retains substantial `+24`-like population.

## Quantitative Summary

| CV | FES minima, neutral / anion | Circular FES separation | Density overlap | JS distance |
| --- | --- | ---: | ---: | ---: |
| `tau` | -175.5 deg / 62.5 deg | 122.0 deg | 0.145 | 0.834 |
| `gamma` | -115.5 deg / 23.5 deg | 139.0 deg | 0.439 | 0.579 |
| `gamma_prime` | -116.5 deg / -140.0 deg | 23.5 deg | 0.434 | 0.601 |

The population windows are wrap-safe. For example, the `tau` trans population combines both `angle >= 150 deg` and `angle < -150 deg`.

| CV | Neutral WTMetaD key populations | Anion WTMetaD key populations |
| --- | --- | --- |
| `tau` | trans +/-180: 84.7%; +60: 14.5% | trans +/-180: 0.0%; +60: 100.0% |
| `gamma` | +24-like: 30.8%; -140-like: 56.8% | +24-like: 48.5%; -140-like: 51.5% |
| `gamma_prime` | +24-like: 33.0%; -140-like: 53.4% | +24-like: 59.4%; -140-like: 40.6% |

## Reliability Caveats

- Neutral WTMetaD-only density is weight-limited: ESS 878.2, top 1% weight mass 88.4%.
- Anion WTMetaD density is healthier: ESS 12647.2, top 1% weight mass 37.2%.
- Extending neutral from 150 ns to 200 ns did not improve reweighted ESS; the added frames mostly have low normalized weight.
- HILLS-based FES basin identities are more reliable than fine density-derived FES peak heights, especially for neutral.
- The neutral basin-adjusted plot is supplemental because the anion basin-sampling campaign did not complete.

## Files

- `biased_angle_distributions_periodic_5deg.png`
- `biased_angle_fes_periodic_common_grid.png`
- `neutral_basin_adjusted_vs_anion_wtmeta_periodic_5deg.png`
- `periodic_comparison_metrics.csv`
- `fes_basin_minima_periodic.csv`
- `distribution_population_periodic.csv`
- `MANIFEST.md`
