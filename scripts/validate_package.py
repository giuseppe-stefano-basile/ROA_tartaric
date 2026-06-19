#!/usr/bin/env python3
"""Validate the AMOEBA QM/ROA handoff package."""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
from collections import defaultdict
from pathlib import Path

import mdtraj as md
from mdtraj.formats import DCDTrajectoryFile


DIHEDRAL_ATOMS = {
    "neutral": {
        "tau": [3, 5, 9, 13],
        "beta_oh": [5, 3, 1, 2],
        "beta_oh_prime": [9, 13, 15, 16],
        "gamma": [4, 3, 5, 9],
        "gamma_prime": [14, 13, 9, 5],
        "alpha_oh": [7, 6, 5, 9],
        "alpha_oh_prime": [11, 10, 9, 5],
    },
    "anion": {
        "tau": [2, 4, 8, 12],
        "alpha_oh": [6, 5, 4, 8],
        "alpha_oh_prime": [10, 9, 8, 4],
        "gamma": [14, 12, 8, 4],
        "gamma_prime": [1, 2, 4, 8],
    },
}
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
        return path

    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("wb") as out:
        for part in parts:
            with part.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    out.write(chunk)
    actual = sha256_file(tmp)
    if actual != expected:
        tmp.unlink(missing_ok=True)
        raise SystemExit(f"Reassembled checksum mismatch: {rel}")
    tmp.replace(path)
    return path


def dcd_frame_count(path: Path) -> int:
    with DCDTrajectoryFile(str(path)) as handle:
        return len(handle)


def wrap_deg(value: float) -> float:
    return (value + 180.0) % 360.0 - 180.0


def circular_delta(a: float, b: float) -> float:
    return wrap_deg(a - b)


def check_dihedrals(row: dict[str, str], traj: md.Trajectory) -> None:
    specs = DIHEDRAL_ATOMS[row["charge_state"]]
    names = [name for name in specs if row.get(f"{name}_deg")]
    if not names:
        return
    atom_indices = [[index - 1 for index in specs[name]] for name in names]
    actual = md.compute_dihedrals(traj, atom_indices)[0]
    for name, angle_rad in zip(names, actual, strict=True):
        expected = float(row[f"{name}_deg"])
        got = wrap_deg(math.degrees(float(angle_rad)))
        if abs(circular_delta(got, expected)) > 0.5:
            raise ValueError(
                f"{row['frame_id']}: {name} mismatch index={expected:.3f} coordinate={got:.3f}"
            )


def parse_state_log(path: Path) -> tuple[int, float, float]:
    with path.open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        header = [item.strip().strip("#").strip('"') for item in header]
        idx = {name: i for i, name in enumerate(header)}
        if "Temperature (K)" not in idx:
            raise ValueError(f"{path}: missing Temperature column")
        rows = []
        for row in reader:
            if not row:
                continue
            values = [float(item) for item in row]
            if any(not math.isfinite(value) for value in values):
                raise ValueError(f"{path}: non-finite value")
            rows.append(values)
    temps = [row[idx["Temperature (K)"]] for row in rows]
    densities = [row[idx["Density (g/mL)"]] for row in rows if "Density (g/mL)" in idx]
    if not temps:
        raise ValueError(f"{path}: no data rows")
    mean_temp = sum(temps) / len(temps)
    mean_density = sum(densities) / len(densities) if densities else float("nan")
    if not (250.0 <= mean_temp <= 350.0):
        raise ValueError(f"{path}: unreasonable mean temperature {mean_temp}")
    if densities and not (0.80 <= mean_density <= 1.20):
        raise ValueError(f"{path}: unreasonable mean density {mean_density}")
    return len(rows), mean_temp, mean_density


def load_indexes(root: Path) -> list[dict[str, str]]:
    rows = []
    for path in sorted((root / "frame_index").glob("*.csv")):
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                row["_index_file"] = path.name
                rows.append(row)
    return rows


def validate(root: Path) -> None:
    manifest = root / "MANIFEST.tsv"
    checksums = root / "checksums.sha256"
    if not manifest.exists() or not checksums.exists():
        raise SystemExit("Missing MANIFEST.tsv or checksums.sha256")

    with checksums.open() as handle:
        checksum_map = {}
        for line in handle:
            sha, rel = line.rstrip("\n").split("  ", 1)
            checksum_map[rel] = sha

    manifest_rows = list(csv.DictReader(manifest.open(newline=""), delimiter="\t"))
    for row in manifest_rows:
        rel = row["package_path"]
        path = ensure_trajectory_available(root, rel)
        if not path.exists():
            raise SystemExit(f"Manifest entry missing: {rel}")
        if path.stat().st_size == 0 and path.suffix == ".dcd":
            raise SystemExit(f"Zero-byte DCD should not be included: {rel}")
        actual = sha256_file(path)
        if actual != row["sha256"]:
            raise SystemExit(f"Manifest checksum mismatch: {rel}")
        if rel in checksum_map and actual != checksum_map[rel]:
            raise SystemExit(f"checksums.sha256 mismatch: {rel}")

    log_count = 0
    for path in root.rglob("*.log"):
        first = path.read_text(errors="replace").splitlines()[:1]
        if first and first[0].startswith('#"Step"'):
            parse_state_log(path)
            log_count += 1

    rows = load_indexes(root)
    by_traj: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        path = ensure_trajectory_available(root, row["trajectory_path"])
        top = root / row["topology_path"]
        if not path.exists():
            raise SystemExit(f"Frame index trajectory missing: {row['frame_id']} -> {row['trajectory_path']}")
        if not top.exists():
            raise SystemExit(f"Frame index topology missing: {row['frame_id']} -> {row['topology_path']}")
        if row["source_kind"] == "dcd":
            by_traj[row["trajectory_path"]].append(row)
        elif row["source_kind"] == "pdb":
            md.load(str(path))

    for traj_rel, traj_rows in sorted(by_traj.items()):
        traj_path = root / traj_rel
        n_frames = dcd_frame_count(traj_path)
        frames = [int(row["frame"]) for row in traj_rows]
        if min(frames) < 0 or max(frames) >= n_frames:
            raise SystemExit(f"Frame index out of range for {traj_rel}")
        sample_frames = sorted({0, n_frames // 2, n_frames - 1})
        top = root / traj_rows[0]["topology_path"]
        rows_by_frame = {}
        for row in traj_rows:
            rows_by_frame.setdefault(int(row["frame"]), row)
        for frame in sample_frames:
            traj = md.load_frame(str(traj_path), frame, top=str(top))
            check_dihedrals(rows_by_frame[frame], traj)

    readme = (root / "README.md").read_text()
    qc = (root / "PHYSICS_QC.md").read_text()
    required_phrases = [
        "Anion basin sampling is incomplete",
        "Neutral WTMetaD density is ESS-limited",
        "no combined anion basin analysis exists",
    ]
    for phrase in required_phrases:
        if phrase not in readme and phrase not in qc:
            raise SystemExit(f"Missing required caveat phrase: {phrase}")

    print(f"Validated {len(manifest_rows)} manifest entries")
    print(f"Validated {log_count} OpenMM state logs")
    print(f"Validated {len(by_traj)} indexed DCD trajectories")
    print("Package validation passed")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--package-root", type=Path, default=Path.cwd())
    args = parser.parse_args()
    validate(args.package_root.resolve())


if __name__ == "__main__":
    main()
