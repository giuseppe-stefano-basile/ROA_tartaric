#!/usr/bin/env python3
"""Extract a QM/ROA frame from the AMOEBA handoff package."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import mdtraj as md


SOLUTE_ATOMS = {"neutral": 16, "anion": 14}
SPLIT_TRAJECTORIES = {
    "data/amoeba/anion/wtmeta/production/metad_150ns/wtmeta.dcd": (
        "1d75a68c27abfe550982b920bf6569118d8549c31f2f792c74da6e3eb9ae8848"
    ),
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def find_package_root(start: Path) -> Path:
    current = start.resolve()
    for candidate in [current, *current.parents]:
        if (candidate / "MANIFEST.tsv").exists() and (candidate / "frame_index").is_dir():
            return candidate
    raise SystemExit("Could not find package root containing MANIFEST.tsv and frame_index/")


def load_indexes(root: Path) -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    for path in sorted((root / "frame_index").glob("*.csv")):
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                frame_id = row.get("frame_id", "")
                if frame_id and frame_id not in rows:
                    rows[frame_id] = row
    return rows


def ensure_trajectory_available(root: Path, rel: str) -> Path:
    path = root / rel
    if path.exists():
        return path
    expected = SPLIT_TRAJECTORIES.get(rel)
    if expected is None:
        return path

    parts_dir = path.with_name(path.name + ".parts")
    parts = sorted(parts_dir.glob(path.name + ".part-*"))
    if not parts:
        raise SystemExit(f"Missing trajectory and split parts: {rel}")

    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("wb") as out:
        for part in parts:
            with part.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    out.write(chunk)
    actual = sha256_file(tmp)
    if actual != expected:
        tmp.unlink(missing_ok=True)
        raise SystemExit(f"Reassembled checksum mismatch for {rel}")
    tmp.replace(path)
    return path


def save_xyz(traj: md.Trajectory, path: Path) -> None:
    coords = traj.xyz[0] * 10.0
    with path.open("w") as handle:
        handle.write(f"{traj.n_atoms}\n")
        handle.write(f"{path.stem}\n")
        for atom, xyz in zip(traj.topology.atoms, coords, strict=True):
            symbol = atom.element.symbol if atom.element is not None else atom.name[0]
            handle.write(f"{symbol:2s} {xyz[0]:14.8f} {xyz[1]:14.8f} {xyz[2]:14.8f}\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--frame-id", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--package-root", type=Path)
    args = parser.parse_args()

    root = args.package_root.resolve() if args.package_root else find_package_root(Path.cwd())
    indexes = load_indexes(root)
    if args.frame_id not in indexes:
        raise SystemExit(f"Unknown frame id: {args.frame_id}")
    row = indexes[args.frame_id]

    topology = root / row["topology_path"]
    trajectory = ensure_trajectory_available(root, row["trajectory_path"])
    if row["source_kind"] == "dcd":
        traj = md.load_frame(str(trajectory), int(row["frame"]), top=str(topology))
    elif row["source_kind"] == "pdb":
        traj = md.load(str(trajectory))
    else:
        raise SystemExit(f"Unsupported source_kind: {row['source_kind']}")

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    stem = args.frame_id
    full_pdb = out / f"{stem}.pdb"
    full_xyz = out / f"{stem}.xyz"
    solute_pdb = out / f"{stem}_solute.pdb"
    solute_xyz = out / f"{stem}_solute.xyz"
    metadata = out / f"{stem}_metadata.json"

    traj.save_pdb(str(full_pdb))
    save_xyz(traj, full_xyz)
    solute_n = SOLUTE_ATOMS.get(row["charge_state"])
    if solute_n is None:
        raise SystemExit(f"Cannot infer solute atom count for charge state {row['charge_state']}")
    solute = traj.atom_slice(range(solute_n))
    solute.save_pdb(str(solute_pdb))
    save_xyz(solute, solute_xyz)
    metadata.write_text(json.dumps(row, indent=2) + "\n")
    print(full_pdb)
    print(full_xyz)
    print(solute_pdb)
    print(solute_xyz)


if __name__ == "__main__":
    main()
