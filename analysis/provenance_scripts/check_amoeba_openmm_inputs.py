#!/usr/bin/env python3
"""Validate TINKER/AMOEBA inputs before OpenMM+PLUMED production runs."""

from __future__ import annotations

import argparse
import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
COMMENT_RE = re.compile(r"[#!].*$")


@dataclass
class TinkerAtom:
    index: int
    name: str
    x: float
    y: float
    z: float
    atom_type: int
    bonds: list[int]


@dataclass
class ParameterSummary:
    atom_lines: dict[int, str]
    vdw_types: set[int]
    multipole_charges: dict[int, float]
    polarize_types: set[int]
    counts: Counter[str]
    duplicate_atom_types: dict[int, list[str]]


def strip_comment(line: str) -> str:
    return COMMENT_RE.sub("", line).split("!", 1)[0].strip()


def parse_xyz(path: Path) -> tuple[list[TinkerAtom], tuple[float, float, float] | None]:
    lines = path.read_text(errors="replace").splitlines()
    if not lines:
        raise ValueError(f"{path} is empty")
    try:
        natoms = int(lines[0].split()[0])
    except (IndexError, ValueError) as exc:
        raise ValueError(f"{path}: first line must start with atom count") from exc

    atom_start = 1
    box: tuple[float, float, float] | None = None
    if len(lines) > 1:
        parts = lines[1].split()
        if len(parts) == 6 and parts[0] != "1":
            try:
                a, b, c = (float(parts[i]) for i in range(3))
                alpha, beta, gamma = (float(parts[i]) for i in range(3, 6))
            except ValueError as exc:
                raise ValueError(f"{path}: invalid periodic box line") from exc
            if not all(abs(angle - 90.0) < 1.0e-3 for angle in (alpha, beta, gamma)):
                raise ValueError(f"{path}: only orthorhombic boxes are supported by this validator")
            box = (a, b, c)
            atom_start = 2

    atoms: list[TinkerAtom] = []
    for line_no, line in enumerate(lines[atom_start : atom_start + natoms], start=atom_start + 1):
        parts = line.split()
        if len(parts) < 6:
            raise ValueError(f"{path}:{line_no}: expected at least 6 TINKER XYZ columns")
        try:
            atom = TinkerAtom(
                index=int(parts[0]),
                name=parts[1],
                x=float(parts[2]),
                y=float(parts[3]),
                z=float(parts[4]),
                atom_type=int(parts[5]),
                bonds=[int(value) for value in parts[6:]],
            )
        except ValueError as exc:
            raise ValueError(f"{path}:{line_no}: invalid TINKER XYZ atom line") from exc
        atoms.append(atom)

    if len(atoms) != natoms:
        raise ValueError(f"{path}: expected {natoms} atoms, found {len(atoms)}")
    if [atom.index for atom in atoms] != list(range(1, natoms + 1)):
        raise ValueError(f"{path}: atom indices must be contiguous and 1-based")
    return atoms, box


def parse_parameters(paths: list[Path]) -> ParameterSummary:
    atom_line_variants: dict[int, set[str]] = defaultdict(set)
    vdw_types: set[int] = set()
    multipole_charges: dict[int, float] = {}
    polarize_types: set[int] = set()
    counts: Counter[str] = Counter()

    for path in paths:
        for raw in path.read_text(errors="replace").splitlines():
            clean = strip_comment(raw)
            if not clean:
                continue
            parts = clean.split()
            key = parts[0].lower()
            counts[key] += 1
            if key == "atom" and len(parts) >= 2:
                try:
                    atom_type = int(parts[1])
                except ValueError:
                    continue
                atom_line_variants[atom_type].add(" ".join(parts))
            elif key == "vdw" and len(parts) >= 2:
                try:
                    vdw_types.add(int(parts[1]))
                except ValueError:
                    continue
            elif key == "multipole" and len(parts) >= 3:
                try:
                    atom_type = int(parts[1])
                    charge = float(parts[-1])
                except ValueError:
                    continue
                multipole_charges.setdefault(atom_type, charge)
            elif key == "polarize" and len(parts) >= 2:
                try:
                    polarize_types.add(int(parts[1]))
                except ValueError:
                    continue

    duplicate_atom_types = {
        atom_type: sorted(lines)
        for atom_type, lines in atom_line_variants.items()
        if len(lines) > 1
    }
    atom_lines = {atom_type: next(iter(lines)) for atom_type, lines in atom_line_variants.items()}
    return ParameterSummary(
        atom_lines=atom_lines,
        vdw_types=vdw_types,
        multipole_charges=multipole_charges,
        polarize_types=polarize_types,
        counts=counts,
        duplicate_atom_types=duplicate_atom_types,
    )


def load_species_config(species: str, config: Path) -> dict:
    data = json.loads(config.read_text())
    if species not in data:
        raise KeyError(f"{species} is not present in {config}")
    return data[species]


def estimate_charge(atoms: list[TinkerAtom], params: ParameterSummary) -> float | None:
    total = 0.0
    for atom in atoms:
        charge = params.multipole_charges.get(atom.atom_type)
        if charge is None:
            return None
        total += charge
    return total


def check_openmm_load(
    xyz: Path,
    parameters: list[Path],
    mutual_epsilon: float,
    box: tuple[float, float, float] | None,
) -> tuple[list[str], list[str]]:
    warnings: list[str] = []
    fatal: list[str] = []
    try:
        from openmm import Vec3, unit
        from openmm.app import PME
        from openmm.app.tinkerfiles import TinkerFiles
    except Exception as exc:  # noqa: BLE001 - import diagnostics are the point.
        fatal.append(f"Could not import OpenMM TinkerFiles support: {exc}")
        return warnings, fatal

    try:
        unit_cell = None
        if box is not None:
            unit_cell = Vec3(*(value * 0.1 for value in box)) * unit.nanometer
        tinker = TinkerFiles(str(xyz), [str(path) for path in parameters], unitCellDimensions=unit_cell)
        system = tinker.createSystem(
            nonbondedMethod=PME,
            nonbondedCutoff=1.0 * unit.nanometer,
            vdwCutoff=1.0 * unit.nanometer,
            polarization="mutual",
            mutualInducedTargetEpsilon=mutual_epsilon,
            ewaldErrorTolerance=5.0e-4,
        )
    except Exception as exc:  # noqa: BLE001 - surface exact loader failure.
        fatal.append(f"OpenMM could not create the AMOEBA System: {exc}")
        return warnings, fatal

    force_names = [system.getForce(index).__class__.__name__ for index in range(system.getNumForces())]
    required_forces = {"AmoebaMultipoleForce", "AmoebaVdwForce"}
    missing = sorted(required_forces.difference(force_names))
    if missing:
        fatal.append("OpenMM System is missing required AMOEBA forces: " + ", ".join(missing))
    if "PeriodicTorsionForce" not in force_names:
        warnings.append("OpenMM System has no PeriodicTorsionForce; check solute torsion coverage.")
    if "AmoebaTorsionTorsionForce" not in force_names:
        warnings.append("OpenMM System has no AmoebaTorsionTorsionForce; check torsion-torsion coverage.")
    warnings.append("OpenMM force objects: " + ", ".join(force_names))
    return warnings, fatal


def write_report(path: Path | None, lines: list[str]) -> None:
    text = "\n".join(lines) + "\n"
    if path is None:
        print(text)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--species", choices=["neutral", "anion"], required=True)
    parser.add_argument("--xyz", type=Path, required=True)
    parser.add_argument("--parameters", type=Path, nargs="+", required=True)
    parser.add_argument("--config", type=Path, default=REPO_ROOT / "config/dihedrals.json")
    parser.add_argument("--expected-charge", type=float)
    parser.add_argument("--charge-tolerance", type=float, default=0.05)
    parser.add_argument("--mutual-epsilon", type=float, default=1.0e-5)
    parser.add_argument("--skip-openmm-load", action="store_true")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()

    report = [f"# OpenMM AMOEBA input validation: {args.species}", ""]
    fatal: list[str] = []
    warnings: list[str] = []

    if not args.xyz.exists():
        fatal.append(f"Missing TINKER XYZ file: {args.xyz}")
    missing_parameters = [path for path in args.parameters if not path.exists()]
    fatal.extend(f"Missing parameter file: {path}" for path in missing_parameters)

    atoms: list[TinkerAtom] = []
    box = None
    params = ParameterSummary({}, set(), {}, set(), Counter(), {})
    if not fatal:
        try:
            atoms, box = parse_xyz(args.xyz)
            params = parse_parameters(args.parameters)
        except Exception as exc:  # noqa: BLE001
            fatal.append(str(exc))

    if atoms:
        used_types = {atom.atom_type for atom in atoms}
        report.extend(
            [
                "## Coordinate Summary",
                f"- atoms: {len(atoms)}",
                f"- atom_types_used: {len(used_types)}",
                f"- periodic_box_angstrom: {box if box is not None else 'not present'}",
                "",
            ]
        )

        missing_atom = sorted(used_types.difference(params.atom_lines))
        missing_vdw = sorted(used_types.difference(params.vdw_types))
        missing_multipole = sorted(used_types.difference(params.multipole_charges))
        missing_polarize = sorted(used_types.difference(params.polarize_types))
        if missing_atom:
            fatal.append("Missing atom definitions for types: " + ", ".join(map(str, missing_atom)))
        if missing_vdw:
            fatal.append("Missing VDW parameters for types: " + ", ".join(map(str, missing_vdw)))
        if missing_multipole:
            fatal.append("Missing multipoles for types: " + ", ".join(map(str, missing_multipole)))
        if missing_polarize:
            fatal.append("Missing polarizabilities for types: " + ", ".join(map(str, missing_polarize)))
        if params.duplicate_atom_types:
            fatal.append(
                "Duplicate incompatible atom type definitions: "
                + ", ".join(str(key) for key in sorted(params.duplicate_atom_types))
            )

        charge = estimate_charge(atoms, params)
        report.extend(["## Charge Check"])
        if charge is None:
            fatal.append("Could not estimate total charge because some used types lack multipoles.")
            report.append("- total_charge_e: unavailable")
        else:
            report.append(f"- total_charge_e: {charge:.6f}")
            if args.expected_charge is not None and abs(charge - args.expected_charge) > args.charge_tolerance:
                fatal.append(
                    f"Estimated charge {charge:.6f} e differs from expected "
                    f"{args.expected_charge:.6f} e by more than {args.charge_tolerance:.3f} e."
                )
        report.append("")

        species_config = load_species_config(args.species, args.config)
        report.extend(["## Dihedral Atom Indices"])
        for name, spec in species_config["monitor_dihedrals"].items():
            indices = spec["fallback_atoms_gmx"]
            if max(indices) > len(atoms):
                fatal.append(f"{name} uses atom index beyond coordinate atom count: {indices}")
            report.append(f"- {name}: {','.join(str(index) for index in indices)}")
        report.append("")

    report.extend(["## Parameter Coverage"])
    report.append(f"- atom_definitions: {len(params.atom_lines)}")
    report.append(f"- vdw_terms: {len(params.vdw_types)}")
    report.append(f"- multipoles: {len(params.multipole_charges)}")
    report.append(f"- polarizabilities: {len(params.polarize_types)}")
    for key in ["bond", "angle", "strbnd", "ureybrad", "torsion", "tortors", "tortor"]:
        report.append(f"- {key}: {params.counts.get(key, 0)}")
    report.append("")
    if params.counts.get("bond", 0) == 0:
        fatal.append("No bond parameters found.")
    if params.counts.get("angle", 0) == 0:
        fatal.append("No angle parameters found.")
    if params.counts.get("torsion", 0) == 0:
        fatal.append("No torsion parameters found.")
    if params.counts.get("tortors", 0) + params.counts.get("tortor", 0) == 0:
        warnings.append("No torsion-torsion parameters found; confirm this is intentional for the chosen Poltype output.")

    if atoms and not args.skip_openmm_load and not fatal:
        openmm_warnings, openmm_fatal = check_openmm_load(args.xyz, args.parameters, args.mutual_epsilon, box)
        warnings.extend(openmm_warnings)
        fatal.extend(openmm_fatal)

    if warnings:
        report.extend(["## Warnings", *[f"- {item}" for item in warnings], ""])
    if fatal:
        report.extend(["## Fatal", *[f"- {item}" for item in fatal], ""])

    write_report(args.report, report)
    if fatal:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
