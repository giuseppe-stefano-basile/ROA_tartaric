#!/usr/bin/env python3
"""Reassemble split trajectory files used to satisfy GitHub LFS object limits."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path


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


def reassemble(root: Path, rel: str, expected: str, overwrite: bool = False) -> Path:
    target = root / rel
    if target.exists():
        actual = sha256_file(target)
        if actual == expected and not overwrite:
            print(f"ok: {rel}")
            return target
        if not overwrite:
            raise SystemExit(f"{rel} exists but checksum does not match; rerun with --overwrite")

    parts_dir = target.with_name(target.name + ".parts")
    parts = sorted(parts_dir.glob(target.name + ".part-*"))
    if not parts:
        raise SystemExit(f"No split parts found in {parts_dir}")

    tmp = target.with_name(target.name + ".tmp")
    with tmp.open("wb") as out:
        for part in parts:
            print(f"adding: {part.relative_to(root)}")
            with part.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    out.write(chunk)

    actual = sha256_file(tmp)
    if actual != expected:
        tmp.unlink(missing_ok=True)
        raise SystemExit(f"Checksum mismatch for {rel}: {actual}")
    tmp.replace(target)
    print(f"reassembled: {rel}")
    return target


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--package-root", type=Path, default=Path.cwd())
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    root = args.package_root.resolve()
    for rel, expected in SPLIT_TRAJECTORIES.items():
        reassemble(root, rel, expected, overwrite=args.overwrite)


if __name__ == "__main__":
    main()
