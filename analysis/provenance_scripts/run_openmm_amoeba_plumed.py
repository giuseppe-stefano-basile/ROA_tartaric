#!/usr/bin/env python3
"""Run OpenMM AMOEBA stages with optional PLUMED biasing."""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path


def import_openmm():
    try:
        import openmm
        from openmm import XmlSerializer, unit
        from openmm.app import (
            CheckpointReporter,
            DCDReporter,
            PME,
            PDBReporter,
            Simulation,
            StateDataReporter,
        )
        from openmm.app.tinkerfiles import TinkerFiles
    except Exception as exc:  # noqa: BLE001
        raise SystemExit(f"Could not import required OpenMM/TINKER modules: {exc}") from exc
    return openmm, XmlSerializer, unit, CheckpointReporter, DCDReporter, PME, PDBReporter, Simulation, StateDataReporter, TinkerFiles


def load_state(path: Path, XmlSerializer):
    return XmlSerializer.deserialize(path.read_text())


def restore_state(simulation, path: Path, XmlSerializer) -> bool:
    """Load a saved state, tolerating extra global parameters from a previous stage."""
    state = load_state(path, XmlSerializer)
    try:
        simulation.context.setState(state)
        return False
    except Exception as exc:  # noqa: BLE001
        if "invalid parameter name" not in str(exc):
            raise
        # States saved from NPT stages include MonteCarloBarostat globals.  WTMetaD
        # stages are NVT, so restore only the dynamical state and box.
        simulation.context.setPeriodicBoxVectors(*state.getPeriodicBoxVectors())
        simulation.context.setPositions(state.getPositions())
        simulation.context.setVelocities(state.getVelocities())
        simulation.context.setTime(state.getTime())
        print(f"Loaded {path} without incompatible global parameters: {exc}", file=sys.stderr)
        return True


def write_metadata(path: Path, args: argparse.Namespace, platform_name: str, properties: dict[str, str]) -> None:
    lines = [
        "# OpenMM AMOEBA Stage Metadata",
        "",
        f"- stage: {args.stage_name}",
        f"- xyz: {args.xyz}",
        f"- parameters: {', '.join(str(path) for path in args.parameters)}",
        f"- platform: {platform_name}",
        f"- properties: {properties}",
        f"- steps: {args.steps}",
        f"- dt_fs: {args.dt_fs}",
        f"- temperature_k: {args.temperature}",
        f"- pressure_bar: {args.pressure if args.npt else 'NVT'}",
        f"- plumed: {args.plumed if args.plumed else 'none'}",
        f"- hydrogen_mass_amu: {args.hydrogen_mass if args.hydrogen_mass is not None else 'default'}",
        f"- reset_velocities: {args.reset_velocities}",
        "",
    ]
    path.write_text("\n".join(lines))


def build_simulation(args: argparse.Namespace, precision: str):
    (
        openmm,
        XmlSerializer,
        unit,
        CheckpointReporter,
        DCDReporter,
        PME,
        PDBReporter,
        Simulation,
        StateDataReporter,
        TinkerFiles,
    ) = import_openmm()

    tinker = TinkerFiles(str(args.xyz), [str(path) for path in args.parameters])
    hydrogen_mass = args.hydrogen_mass * unit.dalton if args.hydrogen_mass is not None else None
    system = tinker.createSystem(
        nonbondedMethod=PME,
        nonbondedCutoff=args.nonbonded_cutoff * unit.nanometer,
        vdwCutoff=args.vdw_cutoff * unit.nanometer,
        hydrogenMass=hydrogen_mass,
        polarization="mutual",
        mutualInducedTargetEpsilon=args.mutual_epsilon,
        ewaldErrorTolerance=args.ewald_tolerance,
    )
    if args.npt:
        system.addForce(openmm.MonteCarloBarostat(args.pressure * unit.bar, args.temperature * unit.kelvin, 25))
    if args.plumed:
        try:
            from openmmplumed import PlumedForce
        except Exception as exc:  # noqa: BLE001
            raise RuntimeError(f"Could not import openmmplumed.PlumedForce: {exc}") from exc
        system.addForce(PlumedForce(args.plumed.read_text()))

    integrator = openmm.LangevinMiddleIntegrator(
        args.temperature * unit.kelvin,
        args.friction / unit.picosecond,
        args.dt_fs * unit.femtosecond,
    )
    platform = openmm.Platform.getPlatformByName(args.platform)
    properties = {"Precision": precision, "DeviceIndex": args.device_index}
    simulation = Simulation(tinker.topology, system, integrator, platform, properties)
    return simulation, tinker, XmlSerializer, unit, DCDReporter, PDBReporter, StateDataReporter, CheckpointReporter, properties


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage-name", default="stage")
    parser.add_argument("--xyz", type=Path, required=True)
    parser.add_argument("--parameters", type=Path, nargs="+", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--input-state", type=Path)
    parser.add_argument("--plumed", type=Path)
    parser.add_argument("--steps", type=int, default=0)
    parser.add_argument("--dt-fs", type=float, default=1.0)
    parser.add_argument("--temperature", type=float, default=300.0)
    parser.add_argument("--pressure", type=float, default=1.0)
    parser.add_argument("--npt", action="store_true")
    parser.add_argument("--minimize", action="store_true")
    parser.add_argument("--minimize-tolerance", type=float, default=10.0)
    parser.add_argument("--minimize-max-iterations", type=int, default=5000)
    parser.add_argument("--friction", type=float, default=1.0)
    parser.add_argument("--nonbonded-cutoff", type=float, default=1.0)
    parser.add_argument("--vdw-cutoff", type=float, default=1.0)
    parser.add_argument("--mutual-epsilon", type=float, default=1.0e-5)
    parser.add_argument("--ewald-tolerance", type=float, default=5.0e-4)
    parser.add_argument("--hydrogen-mass", type=float)
    parser.add_argument("--reset-velocities", action="store_true")
    parser.add_argument("--platform", default=os.environ.get("OPENMM_PLATFORM", "OpenCL"))
    parser.add_argument("--precision", choices=["mixed", "single", "double"], default="mixed")
    parser.add_argument("--fallback-precision", choices=["single", "mixed", "double", "none"], default="single")
    parser.add_argument("--device-index", default=os.environ.get("OPENMM_DEVICE_INDEX", "0"))
    parser.add_argument("--report-interval", type=int, default=1000)
    parser.add_argument("--trajectory-interval", type=int, default=5000)
    parser.add_argument("--checkpoint-interval", type=int, default=5000)
    parser.add_argument("--state-out", type=Path)
    args = parser.parse_args()

    args.xyz = args.xyz.resolve()
    args.parameters = [path.resolve() for path in args.parameters]
    if args.input_state:
        args.input_state = args.input_state.resolve()
    if args.plumed:
        args.plumed = args.plumed.resolve()
    args.outdir.mkdir(parents=True, exist_ok=True)
    os.chdir(args.outdir)

    build_error: Exception | None = None
    precisions = [args.precision]
    if args.fallback_precision != "none" and args.fallback_precision not in precisions:
        precisions.append(args.fallback_precision)
    for precision in precisions:
        try:
            (
                simulation,
                tinker,
                XmlSerializer,
                unit,
                DCDReporter,
                PDBReporter,
                StateDataReporter,
                CheckpointReporter,
                properties,
            ) = build_simulation(args, precision)
            break
        except Exception as exc:  # noqa: BLE001
            build_error = exc
            print(f"OpenMM context creation failed with precision={precision}: {exc}", file=sys.stderr)
    else:
        raise SystemExit(f"Could not create OpenMM {args.platform} context: {build_error}")

    if args.input_state:
        restore_state(simulation, args.input_state, XmlSerializer)
        if args.reset_velocities:
            simulation.context.setVelocitiesToTemperature(args.temperature * unit.kelvin)
    else:
        simulation.context.setPositions(tinker.positions)
        simulation.context.setVelocitiesToTemperature(args.temperature * unit.kelvin)

    simulation.reporters.append(DCDReporter(f"{args.stage_name}.dcd", args.trajectory_interval))
    simulation.reporters.append(
        StateDataReporter(
            open(f"{args.stage_name}.log", "w"),
            args.report_interval,
            step=True,
            time=True,
            potentialEnergy=True,
            kineticEnergy=True,
            totalEnergy=True,
            temperature=True,
            volume=True,
            density=True,
            speed=True,
        )
    )
    simulation.reporters.append(CheckpointReporter(f"{args.stage_name}.chk", args.checkpoint_interval))

    write_metadata(Path(f"{args.stage_name}_metadata.md"), args, args.platform, properties)

    if args.minimize:
        simulation.minimizeEnergy(
            tolerance=args.minimize_tolerance * unit.kilojoule_per_mole / unit.nanometer,
            maxIterations=args.minimize_max_iterations,
        )
    if args.steps > 0:
        simulation.step(args.steps)

    state_path = args.state_out or Path("state.xml")
    simulation.saveState(str(state_path))
    simulation.saveCheckpoint(f"{args.stage_name}_final.chk")
    PDBReporter(f"{args.stage_name}_final.pdb", 1).report(simulation, simulation.context.getState(getPositions=True))


if __name__ == "__main__":
    main()
