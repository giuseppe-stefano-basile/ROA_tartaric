# AMOEBA QM/ROA Handoff Repository

This folder is the self-contained, trajectory-first handoff for extracting
structures from the AMOEBA simulations for downstream QM/ROA work.

Start with:

- `PHYSICS_QC.md`: physics and technical validation summary.
- `frame_index/recommended_qm_roa_frames.csv`: first-pass frames to extract.
- `scripts/extract_qm_roa_frame.py`: extracts a frame to PDB and XYZ.
- `MANIFEST.tsv`: source-to-package mapping with checksums and status.

## What Is Included

- Neutral AMOEBA WTMetaD raw DCD trajectories, COLVAR/HILLS, restart/state
  files, topology PDBs, system files, validation reports, and 200 ns analysis.
- Neutral AMOEBA basin sampling with all 12 completed 15 ns replicas, seeds,
  COLVAR files, DCD trajectories, logs, and combined analyses.
- Anion AMOEBA WTMetaD 150 ns raw trajectory, COLVAR/HILLS, restart/state
  files, topology PDB, system files, validation reports, and analysis.
- Incomplete anion basin-sampling setup: all selected seeds and the one visible
  partial replica.
- Curated presentation results and the ROA/PDF reference material.

## Extraction

GitHub LFS rejects individual objects larger than 2,147,483,648 bytes. The
anion WTMetaD trajectory is therefore stored in binary parts under
`data/amoeba/anion/wtmeta/production/metad_150ns/wtmeta.dcd.parts/`.
The extractor and validator automatically reassemble
`data/amoeba/anion/wtmeta/production/metad_150ns/wtmeta.dcd` if it is missing.
Manual reassembly is also available:

```bash
python scripts/reassemble_split_trajectories.py
```

Example:

```bash
python scripts/extract_qm_roa_frame.py \
  --frame-id neutral_wtmeta_51_150ns_frame_018409 \
  --out extracted_frames
```

The extractor writes full-system PDB/XYZ and solute-only PDB/XYZ files. For QM
ROA, the solute-only XYZ is usually the direct starting point.

## Important Caveats

- Neutral WTMetaD density is ESS-limited even after the 200 ns extension.
- Neutral basin sampling is complete but minor-basin retention is weak.
- Anion basin sampling is incomplete and should not be presented as a combined
  basin-sampling result.
- AMOEBA vs OpenFF is not a pure polarization ablation because bonded terms,
  multipoles, water/ion treatment, and engine details also differ.
- Zero-byte minimization DCD placeholders were not copied into this package.
