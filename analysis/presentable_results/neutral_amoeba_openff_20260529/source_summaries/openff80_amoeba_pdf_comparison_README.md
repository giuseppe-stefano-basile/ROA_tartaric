# Neutral OpenFF/OPC 80 ns vs Latest AMOEBA Snapshot vs PDF Results

## Scope And Evidence

- OpenFF source: converged neutral refined WTMetaD snapshot at `runs/openff_sage_opc_refined_wtmeta/final_convergence_extend80/neutral`.
- AMOEBA source: stitched immutable snapshot in `pdf_comparison_openff80_amoeba_latest_20260519/amoeba_stitched_snapshot`, 139530 HILLS rows from 1121 to 140650 ps, i.e. 139.53 ns of WTMetaD.
- PDF evidence: rendered reference pages copied into `pdf_reference_pages/`; text extraction from `ROA_L-Tartaric-1-39-44.pdf` explicitly reports `26 structures with abs(tau) > 150 degrees`.
- Populations are from COLVAR reweighting using the sum of all `.rbias` fields. Intervals are 95% block-bootstrap intervals using 500 ps blocks.
- Biased-CV free energies are from `plumed sum_hills` on stitched HILLS files, integrated over angular windows.

## PDF Targets Used

- Primary QM/ROA tau target: high population in `abs(tau) > 150 deg`.
- Old WHAM/classical tau probability target: strong basin near `tau ~ -60 deg`, represented as `-90 <= tau <= -30 deg`.
- IOCB AMOEBA torsion-page qualitative target: tau trans/edge dominated; gamma/gamma_prime off-center with substantial +/-120-like weight; beta_OH compact near zero; alpha_OH broad/multimodal.

## Convergence Status

- OpenFF `gamma`: 80.00 ns, 40000 hills, last full-stride RMS delta 0.834 kJ/mol and max delta 1.208 kJ/mol.
- OpenFF `gamma_prime`: 80.00 ns, 40000 hills, last full-stride RMS delta 0.322 kJ/mol and max delta 0.802 kJ/mol.
- OpenFF `tau`: 80.00 ns, 40000 hills, last full-stride RMS delta 0.478 kJ/mol and max delta 0.848 kJ/mol.
- AMOEBA tau 120 ns -> latest RMS difference in latest-low-F region: 0.544 kJ/mol; max 1.283 kJ/mol.
- AMOEBA gamma 120 ns -> latest RMS difference in latest-low-F region: 1.499 kJ/mol; max 2.888 kJ/mol.
- AMOEBA gamma_prime 120 ns -> latest RMS difference in latest-low-F region: 0.964 kJ/mol; max 2.163 kJ/mol.
- Interpretation: OpenFF is the more formally converged reference. AMOEBA is much longer than the earlier pilot and looks stable, but the latest-vs-120 ns gamma/gamma_prime drift should still be treated as residual snapshot uncertainty.

## Main Quantitative Comparison

| coordinate / metric | OpenFF/OPC 80 ns | AMOEBA latest | PDF interpretation |
| --- | ---: | ---: | --- |
| tau `p(abs>=150)` | 0.142 [0.121, 0.165] | 0.838 [0.622, 0.992] | QM/ROA target; AMOEBA matches, OpenFF does not |
| tau `p(-90..-30)` | 0.829 [0.803, 0.851] | 0.003 [0.002, 0.004] | old WHAM/classical basin; OpenFF matches old basin, AMOEBA escapes it |
| gamma `p(+/-120 windows)` | 0.067 [0.056, 0.080] | 0.646 [0.455, 0.803] | AMOEBA PDF is off-center; AMOEBA closer |
| gamma `p(|angle|<=30)` | 0.708 [0.682, 0.730] | 0.233 [0.102, 0.399] | near-zero collapse; OpenFF is much more near-zero |
| gamma_prime `p(+/-120 windows)` | 0.063 [0.050, 0.077] | 0.626 [0.447, 0.783] | AMOEBA PDF is off-center; AMOEBA closer |
| gamma_prime `p(|angle|<=30)` | 0.712 [0.684, 0.737] | 0.264 [0.112, 0.450] | near-zero collapse; OpenFF is much more near-zero |
| beta_oh `p(|angle|<=30)` | 0.914 [0.868, 0.947] | 0.620 [0.573, 0.657] | PDF beta_OH compact near 0; OpenFF closer, AMOEBA broader/shifted |
| beta_oh_prime `p(|angle|<=30)` | 0.989 [0.986, 0.991] | 0.587 [0.541, 0.641] | PDF beta_OH compact near 0; OpenFF closer, AMOEBA broader/shifted |


## Distribution-Derived State Free Energies

These values come from the reweighted probabilities, so they are the fairest state-level comparison for PDF populations. Negative means the first state is more favorable.

| coordinate | metric | OpenFF/OPC | AMOEBA latest | interpretation |
| --- | --- | ---: | ---: | --- |
| tau | dF abs>=150 minus -60 | 4.41 kJ/mol | -14.39 kJ/mol | QM/ROA trans window vs old classical basin |
| gamma | dF +/-120 minus near0 | 5.88 kJ/mol | -2.54 kJ/mol | off-center AMOEBA-like proxy vs near-zero |
| gamma_prime | dF +/-120 minus near0 | 6.06 kJ/mol | -2.16 kJ/mol | off-center AMOEBA-like proxy vs near-zero |

For beta_OH, use the direct near-zero populations above; the off-center reference population is nearly zero for OpenFF, so a free-energy ratio is not a stable summary.

## HILLS FES Diagnostics

These are one-dimensional `sum_hills` diagnostics for the biased CVs. They are most useful as a tau cross-check and as a bias-history convergence view; the population comparison above remains the primary PDF distribution test.

| CV | proxy definition | OpenFF HILLS min | AMOEBA HILLS min | OpenFF proxy dF | AMOEBA proxy dF |
| --- | --- | ---: | ---: | ---: | ---: |
| tau | abs>=150 minus -60 | -65.0 deg | -175.5 deg | 2.94 kJ/mol | -25.15 kJ/mol |
| gamma | +/-120 minus near0 | -111.0 deg | -115.5 deg | -1.33 kJ/mol | -11.71 kJ/mol |
| gamma_prime | +/-120 minus near0 | 6.5 deg | -117.0 deg | 2.29 kJ/mol | -13.49 kJ/mol |

For tau, the HILLS FES and the distribution-derived state free energy agree on the same conclusion: OpenFF favors the old -60 basin, while AMOEBA favors the PDF/QM trans window. For gamma/gamma_prime, use the reweighted population and distribution-derived FES table above as the primary PDF comparison; the one-dimensional HILLS profiles are kept mainly as bias-history diagnostics.

## Interpretation

1. Tau is the decisive improvement in AMOEBA. The latest AMOEBA snapshot is trans/edge dominated and agrees with the ROA/QM PDF criterion `abs(tau)>150`; the converged OpenFF/OPC run remains dominated by the old classical `tau ~ -60` basin.
2. Gamma and gamma_prime also move in the AMOEBA/PDF direction. OpenFF keeps them near zero, whereas AMOEBA places much more population in off-center +/-120-like windows, consistent with the AMOEBA curves in the IOCB torsion PDF.
3. The local beta_OH torsions are the counterexample. The PDF panels show compact near-zero beta_OH distributions; OpenFF matches that better than the current AMOEBA snapshot, which is broader and less near-zero concentrated.
4. Alpha_OH remains a qualitative diagnostic rather than a clean target. Both methods are broad/multimodal; AMOEBA has more trans/edge character, while OpenFF has more positive-gauche weight.
5. This is not a pure polarization ablation. AMOEBA changes polarization, multipoles, valence/torsion parameters, water/ion treatment, and the integration engine. The rigorous statement is that the polarizable AMOEBA model is much closer to the PDF/QM backbone/tau picture, while OpenFF/OPC is closer only for the compact beta_OH local rotations.

## Files

- `density_audit/README.md`: audit of histogram normalization, independent recomputation, HILLS-vs-COLVAR checks, time-window sensitivity, and bin sensitivity.
- `analysis/pdf_text_evidence.txt`: extracted PDF text evidence for the tau target.
- `analysis/population_comparison_reweighted.csv`: all population deltas and conservative CI-difference checks.
- `analysis/reweighted_distribution_state_metrics.csv`: state free energies from reweighted probabilities.
- `analysis/biased_cv_fes_state_metrics.csv`: HILLS/sum_hills basin diagnostics for tau/gamma/gamma_prime.
- `analysis/amoeba_fes_convergence_vs_latest.csv`: 50/100/120 ns AMOEBA FES deltas against latest.
- `plots/reweighted_dihedral_density_overlays.png`: all reweighted distributions.
- `plots/reweighted_distribution_fes_overlays.png`: distribution-derived FES overlays.
- `plots/biased_cv_fes_overlay_pdf_windows.png`: HILLS FES overlays with PDF windows.
- `plots/pdf_relevant_population_bars.png`: compact score plot for PDF-relevant metrics.
- `plots/amoeba_fes_convergence.png`: latest AMOEBA FES convergence overlay.
