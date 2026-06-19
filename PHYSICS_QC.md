# Physics And Technical QC

## Verdict

The completed AMOEBA WTMetaD trajectories and the neutral basin-sampling
trajectories are technically stable and usable for structure extraction. The
main limitations are model/provenance caveats, not numerical blow-ups.

## System Composition

- Neutral system: 6439 atoms, 16 solute atoms plus 2141 waters, net charge 0.
- Anion system: 6430 atoms, 14 solute atoms plus 2 Na+ plus 2138 waters, net
  charge 0.
- Anion Na+ uses `amoeba_sodium_type900.prm`, remapped from AMOEBA sodium
  parameters to avoid a Poltype solute atom-type collision.

## Simulation Settings

- Engine: OpenMM `TinkerFiles`.
- Force field route: AMOEBA with PME and mutual polarization.
- Cutoffs: 1.0 nm electrostatic and vdw cutoffs.
- Mutual polarization target epsilon: `1e-5`.
- Ewald tolerance: `5e-4`.
- Integrator: Langevin middle.
- Temperature: 300 K.
- Production timestep: 1 fs.
- Protocol: NPT equilibration followed by NVT WTMetaD production.
- WTMetaD biased CVs: `tau`, `gamma`, and `gamma_prime`.

## Stability Checks

- Completed state logs parse without NaN/inf values.
- Mean temperatures are near 300 K across completed stages.
- NPT densities are near 1.00 g/mL.
- Production COLVAR/HILLS files have finite rows and expected time coverage.

## Completed Sampling

- Neutral WTMetaD 200 ns analysis: 397,762 COLVAR rows, HILLS through
  200,000 ps, ESS about 878 frames, top 1% weight mass about 88%.
- Anion WTMetaD 150 ns analysis: 300,001 COLVAR rows, ESS about 12,647 frames,
  top 1% weight mass about 37%.
- Neutral basin sampling: 12 completed 15 ns replicas. Minor-basin retention is
  weak, so these distributions are best treated as internal density-shape
  diagnostics.
- Anion basin sampling: setup exists, but only one partial visible replica is
  present and no combined anion basin analysis exists.

## Parameterization Caveats

- OpenMM validation found complete atom/vdw/multipole/polarize coverage and the
  expected AMOEBA multipole and vdw forces.
- No torsion-torsion terms are present in the Poltype small-molecule outputs;
  this is documented as a model-completeness limitation.
- Neutral Poltype `OPENME/README.txt` reports a high torsion RMSPD warning
  (`RMSPD = 1.93 kcal/mol`, relative `0.444`), while the neutral dipole fit is
  good.
- Anion Poltype dipole fit is good; the anion system is neutralized with two
  Na+ ions using the remapped type 900 parameter file.

## Technical Issues Seen And Resolved

- An early CUDA PTX mismatch was avoided by running on OpenCL.
- An NPT-to-NVT OpenMM state restore issue with barostat globals was handled by
  restoring dynamical state and box vectors without incompatible globals.
- One neutral extension attempt was killed, but a corrected final 200 ns
  extension is present and used here.
- The neutral 200 ns COLVAR/HILLS are present, but no separate raw DCD was found
  for the early approximately 1.12-51.12 ns stitched interval. The copied raw
  neutral DCD payload covers the available 51.125-150.120 ns production segment
  plus the 150.125-200.000 ns extension segment.
