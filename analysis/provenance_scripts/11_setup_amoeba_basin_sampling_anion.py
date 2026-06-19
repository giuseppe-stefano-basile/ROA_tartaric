#!/usr/bin/env python3
"""Set up anion AMOEBA basin-sampling replicas from final WTMetaD."""

from __future__ import annotations

import argparse
import json
import shutil
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import mdtraj as md
import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
ANGLE_FIELDS = ["tau", "alpha_oh", "alpha_oh_prime", "gamma", "gamma_prime"]


@dataclass(frozen=True)
class Basin:
    name: str
    label: str
    sectors: dict[str, str]
    centers_deg: dict[str, float]


BASINS = [
    Basin(
        name="P60_p24_p24",
        label="tau +60, gamma +24-like, gamma_prime +24-like",
        sectors={"tau": "p60", "gamma": "p24", "gamma_prime": "p24"},
        centers_deg={"tau": 60.0, "gamma": 24.0, "gamma_prime": 24.0},
    ),
    Basin(
        name="P60_p24_m140",
        label="tau +60, gamma +24-like, gamma_prime -140-like",
        sectors={"tau": "p60", "gamma": "p24", "gamma_prime": "m140"},
        centers_deg={"tau": 60.0, "gamma": 24.0, "gamma_prime": -140.0},
    ),
    Basin(
        name="P60_m140_p24",
        label="tau +60, gamma -140-like, gamma_prime +24-like",
        sectors={"tau": "p60", "gamma": "m140", "gamma_prime": "p24"},
        centers_deg={"tau": 60.0, "gamma": -140.0, "gamma_prime": 24.0},
    ),
    Basin(
        name="P60_m140_m140",
        label="tau +60, gamma -140-like, gamma_prime -140-like",
        sectors={"tau": "p60", "gamma": "m140", "gamma_prime": "m140"},
        centers_deg={"tau": 60.0, "gamma": -140.0, "gamma_prime": -140.0},
    ),
]


def read_colvar(path: Path) -> tuple[list[str], np.ndarray]:
    fields: list[str] = []
    rows: list[list[float]] = []
    with path.open() as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("#! FIELDS"):
                fields = stripped.split()[2:]
            elif stripped.startswith("#"):
                continue
            else:
                rows.append([float(value) for value in stripped.split()])
    if not fields or not rows:
        raise ValueError(f"No COLVAR data in {path}")
    data = np.asarray(rows, dtype=float)
    if data.shape[1] != len(fields):
        raise ValueError(f"{path} has {data.shape[1]} columns for {len(fields)} fields")
    return fields, data


def wrap_deg(values: np.ndarray | float) -> np.ndarray | float:
    return (np.asarray(values) + 180.0) % 360.0 - 180.0


def circular_delta_deg(values: np.ndarray, center: float) -> np.ndarray:
    return wrap_deg(values - center)


def angle_sector(values: np.ndarray, sector: str) -> np.ndarray:
    if sector == "p60":
        return (values >= 30.0) & (values <= 90.0)
    if sector == "p24":
        return (values >= -30.0) & (values <= 90.0)
    if sector == "m140":
        return values <= -110.0
    raise ValueError(sector)


def basin_mask(basin: Basin, angles: dict[str, np.ndarray]) -> np.ndarray:
    mask = np.ones(len(next(iter(angles.values()))), dtype=bool)
    for name, sector in basin.sectors.items():
        mask &= angle_sector(angles[name], sector)
    return mask


def normalized_metad_weights(fields: list[str], data: np.ndarray, temperature: float) -> np.ndarray:
    field_index = {name: index for index, name in enumerate(fields)}
    rbias_fields = [name for name in fields if name.endswith(".rbias")]
    if not rbias_fields:
        return np.ones(data.shape[0]) / data.shape[0]
    beta = 1.0 / (0.00831446261815324 * temperature)
    logw = beta * np.sum([data[:, field_index[name]] for name in rbias_fields], axis=0)
    weights = np.exp(logw - np.nanmax(logw))
    return weights / np.nansum(weights)


def choose_representatives(
    basin: Basin,
    fields: list[str],
    data: np.ndarray,
    weights: np.ndarray,
    dcd_start_ps: float,
    dcd_end_ps: float,
    dcd_stride_ps: float,
    replicas: int,
    min_separation_ps: float,
) -> list[dict[str, float | int | str]]:
    field_index = {name: index for index, name in enumerate(fields)}
    angles = {
        name: wrap_deg(np.rad2deg(data[:, field_index[name]]))
        for name in ["tau", "gamma", "gamma_prime"]
    }
    mask = basin_mask(basin, angles)
    time_ps = data[:, field_index["time"]]
    mask &= (time_ps >= dcd_start_ps) & (time_ps <= dcd_end_ps)
    candidate_indices = np.where(mask)[0]
    if len(candidate_indices) < replicas:
        raise ValueError(f"{basin.name} has only {len(candidate_indices)} DCD-backed candidates")

    score = np.zeros(len(candidate_indices), dtype=float)
    widths = {"tau": 20.0, "gamma": 30.0, "gamma_prime": 30.0}
    for name, center in basin.centers_deg.items():
        delta = circular_delta_deg(angles[name][candidate_indices], center)
        score += np.square(delta / widths[name])
    score -= 0.05 * np.log(np.maximum(weights[candidate_indices], 1.0e-300) / np.max(weights[candidate_indices]))
    order = candidate_indices[np.argsort(score)]

    selected: list[int] = []
    for minimum in [min_separation_ps, 5000.0, 1000.0, 0.0]:
        selected = []
        for index in order:
            if all(abs(time_ps[index] - time_ps[previous]) >= minimum for previous in selected):
                selected.append(int(index))
            if len(selected) == replicas:
                break
        if len(selected) == replicas:
            break
    if len(selected) != replicas:
        raise ValueError(f"Could not select {replicas} representatives for {basin.name}")

    representatives: list[dict[str, float | int | str]] = []
    for rep_index, colvar_index in enumerate(selected, start=1):
        t_ps = float(time_ps[colvar_index])
        dcd_frame = int(round((t_ps - dcd_start_ps) / dcd_stride_ps))
        representatives.append(
            {
                "replica": rep_index,
                "colvar_index": int(colvar_index),
                "time_ps": t_ps,
                "dcd_frame": dcd_frame,
                "weight": float(weights[colvar_index]),
                "tau_deg": float(angles["tau"][colvar_index]),
                "gamma_deg": float(angles["gamma"][colvar_index]),
                "gamma_prime_deg": float(angles["gamma_prime"][colvar_index]),
            }
        )
    return representatives


def plumed_print_text() -> str:
    return """# Anion AMOEBA basin-sampling print-only monitor.
UNITS LENGTH=nm TIME=ps ENERGY=kj/mol
WHOLEMOLECULES ENTITY0=1-14

tau: TORSION ATOMS=2,4,8,12
alpha_oh: TORSION ATOMS=6,5,4,8
alpha_oh_prime: TORSION ATOMS=10,9,8,4
gamma: TORSION ATOMS=14,12,8,4
gamma_prime: TORSION ATOMS=1,2,4,8

PRINT STRIDE=500 ARG=tau,alpha_oh,alpha_oh_prime,gamma,gamma_prime FILE=COLVAR
"""


def script_texts(ns: float, parallel_replicas: int) -> dict[str, str]:
    steps = int(round(ns * 1_000_000))
    run_replica = f"""#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

require_system
BASIN="${{BASIN:?Set BASIN, e.g. P60_p24_p24}}"
REP="${{REP:?Set REP, e.g. 1}}"
REPLICA_DIR="replicas/${{BASIN}}/rep${{REP}}"
INPUT_STATE="seeds/${{BASIN}}/rep${{REP}}/state.xml"
PLUMED_FILE="${{REPLICA_DIR}}/plumed_printonly.dat"
if [[ ! -f "$INPUT_STATE" ]]; then
  echo "Missing $INPUT_STATE" >&2
  exit 2
fi
mkdir -p "$REPLICA_DIR"
cp plumed/plumed_printonly.dat "$PLUMED_FILE"

run_stage \\
  --stage-name basin \\
  --xyz system/system.xyz \\
  --parameters "${{PARAMS[@]}}" \\
  --outdir "$REPLICA_DIR" \\
  --input-state "$INPUT_STATE" \\
  --plumed "$PLUMED_FILE" \\
  --steps "${{BASIN_STEPS:-{steps}}}" \\
  --dt-fs "${{DT_FS:-1.0}}" \\
  --temperature "$TEMP" \\
  --state-out state.xml \\
  --report-interval "${{REPORT_INTERVAL:-1000}}" \\
  --trajectory-interval "${{TRAJECTORY_INTERVAL:-5000}}" \\
  --checkpoint-interval "${{CHECKPOINT_INTERVAL:-5000}}"
"""
    jobs = [
        "P60_p24_p24 1 $GPU0", "P60_p24_p24 2 $GPU1", "P60_p24_p24 3 $GPU0",
        "P60_p24_m140 1 $GPU1", "P60_p24_m140 2 $GPU0", "P60_p24_m140 3 $GPU1",
        "P60_m140_p24 1 $GPU0", "P60_m140_p24 2 $GPU1", "P60_m140_p24 3 $GPU0",
        "P60_m140_m140 1 $GPU1", "P60_m140_m140 2 $GPU0", "P60_m140_m140 3 $GPU1",
    ]
    job_lines = "\n  ".join(f'"{job}"' for job in jobs)
    launch_campaign = f"""#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

GPU0="${{GPU0:-1}}"
GPU1="${{GPU1:-1}}"
ENV_NAME="${{ENV_NAME:-amoeba-openmm-plumed}}"
PARALLEL_REPLICAS="${{PARALLEL_REPLICAS:-{parallel_replicas}}}"
mkdir -p logs

jobs=(
  {job_lines}
)

for ((i=0; i<${{#jobs[@]}}; i+=PARALLEL_REPLICAS)); do
  pids=()
  for ((offset=0; offset<PARALLEL_REPLICAS; offset++)); do
    index=$((i + offset))
    if (( index >= ${{#jobs[@]}} )); then
      continue
    fi
    read -r basin rep gpu <<< "${{jobs[$index]}}"
    log="logs/${{basin}}_rep${{rep}}.log"
    echo "Launching $basin rep$rep on GPU $gpu at $(date -Is)" | tee -a logs/campaign.log
    (
      GPU_ID="$gpu" OPENMM_DEVICE_INDEX="$gpu" ENV_NAME="$ENV_NAME" BASIN="$basin" REP="$rep" bash ./run_replica.sh
    ) > "$log" 2>&1 &
    pids+=("$!")
  done
  for pid in "${{pids[@]}}"; do
    wait "$pid"
  done
done

echo "Campaign completed at $(date -Is)" | tee -a logs/campaign.log
"""
    launch_nohup = """#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
setsid bash ./launch_campaign.sh > basin_sampling.nohup.log 2>&1 < /dev/null &
echo $! > basin_sampling.pid
echo "Launched basin-sampling campaign PID $(cat basin_sampling.pid)"
"""
    analyze = """#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ENV_NAME="${ENV_NAME:-amoeba-openmm-plumed}"
CONDA_EXE="${CONDA_EXE:-/home/utente/miniconda3/bin/conda}"
"$CONDA_EXE" run --no-capture-output -n "$ENV_NAME" python ../../..//scripts/analyze_amoeba_basin_sampling_anion.py . --out analysis/combined
"""
    return {
        "run_replica.sh": run_replica,
        "launch_campaign.sh": launch_campaign,
        "launch_nohup.sh": launch_nohup,
        "analyze_campaign.sh": analyze,
    }


def build_seed_states(args: argparse.Namespace, campaign: Path, reps: dict[str, list[dict[str, float | int | str]]]) -> None:
    import openmm
    from openmm import XmlSerializer, unit
    from openmm.app import PME, Simulation
    from openmm.app.tinkerfiles import TinkerFiles

    tinker = TinkerFiles(str(campaign / "system/system.xyz"), [str(path) for path in args.parameters])
    system = tinker.createSystem(
        nonbondedMethod=PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        vdwCutoff=1.0 * unit.nanometer,
        polarization="mutual",
        mutualInducedTargetEpsilon=1.0e-5,
        ewaldErrorTolerance=5.0e-4,
    )
    integrator = openmm.LangevinMiddleIntegrator(args.temperature * unit.kelvin, 1.0 / unit.picosecond, 1.0 * unit.femtosecond)
    platform = openmm.Platform.getPlatformByName(args.platform)
    simulation = Simulation(tinker.topology, system, integrator, platform, {"Precision": "mixed", "DeviceIndex": args.device_index})

    topology = md.load(str(args.topology_pdb)).topology
    needed_frames = sorted({int(rep["dcd_frame"]) for values in reps.values() for rep in values})
    loaded: dict[int, md.Trajectory] = {}
    for frame in needed_frames:
        loaded[frame] = md.load_frame(str(args.dcd), frame, top=topology)

    for basin_name, values in reps.items():
        for rep in values:
            seed_dir = campaign / "seeds" / basin_name / f"rep{rep['replica']}"
            seed_dir.mkdir(parents=True, exist_ok=True)
            traj = loaded[int(rep["dcd_frame"])]
            simulation.context.setPeriodicBoxVectors(*tinker.topology.getPeriodicBoxVectors())
            simulation.context.setPositions(traj.xyz[0] * unit.nanometer)
            simulation.context.setVelocitiesToTemperature(args.temperature * unit.kelvin, int(args.seed + 1000 * len(basin_name) + rep["replica"]))
            state = simulation.context.getState(getPositions=True, getVelocities=True, getEnergy=True, enforcePeriodicBox=True)
            (seed_dir / "state.xml").write_text(XmlSerializer.serialize(state))
            traj.save_pdb(str(seed_dir / "start.pdb"))
            (seed_dir / "metadata.json").write_text(json.dumps(rep, indent=2) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, default=REPO_ROOT / "runs/amoeba_openmm_plumed_wtmeta/anion")
    parser.add_argument("--out", type=Path, default=REPO_ROOT / "runs/amoeba_basin_sampling_full_20260604/anion")
    parser.add_argument("--colvar", type=Path, default=REPO_ROOT / "runs/amoeba_openmm_plumed_wtmeta/anion/metad/COLVAR")
    parser.add_argument("--dcd", type=Path, default=REPO_ROOT / "runs/amoeba_openmm_plumed_wtmeta/anion/metad/wtmeta.dcd")
    parser.add_argument("--topology-pdb", type=Path, default=REPO_ROOT / "runs/amoeba_openmm_plumed_wtmeta/anion/metad/wtmeta_final.pdb")
    parser.add_argument("--replicas", type=int, default=3)
    parser.add_argument("--ns", type=float, default=15.0)
    parser.add_argument("--temperature", type=float, default=300.0)
    parser.add_argument("--dcd-stride-ps", type=float, default=5.0)
    parser.add_argument("--min-separation-ps", type=float, default=10000.0)
    parser.add_argument("--parallel-replicas", type=int, default=1)
    parser.add_argument("--platform", default="OpenCL")
    parser.add_argument("--device-index", default="1")
    parser.add_argument("--seed", type=int, default=20260604)
    args = parser.parse_args()

    campaign = args.out.resolve()
    campaign.mkdir(parents=True, exist_ok=True)
    for subdir in ["system", "plumed", "config", "replicas", "seeds", "logs", "analysis"]:
        (campaign / subdir).mkdir(exist_ok=True)

    source_system = args.source / "system"
    parameter_paths = [Path(line.strip()) for line in (source_system / "parameters.txt").read_text().splitlines() if line.strip() and not line.lstrip().startswith("#")]
    copied_parameters: list[Path] = []
    for source in [source_system / "system.xyz", source_system / "README.md", *parameter_paths]:
        destination = campaign / "system" / source.name
        shutil.copy2(source, destination)
        if source in parameter_paths:
            copied_parameters.append(destination)
    (campaign / "system/parameters.txt").write_text("\n".join(str(path) for path in copied_parameters) + "\n")
    shutil.copy2(args.source / "common.sh", campaign / "common.sh")

    args.parameters = copied_parameters

    fields, data = read_colvar(args.colvar)
    field_index = {name: index for index, name in enumerate(fields)}
    angles = {
        name: wrap_deg(np.rad2deg(data[:, field_index[name]]))
        for name in ["tau", "gamma", "gamma_prime"]
    }
    weights = normalized_metad_weights(fields, data, args.temperature)

    n_frames = 0
    for chunk in md.iterload(str(args.dcd), top=str(args.topology_pdb), chunk=1000):
        n_frames += chunk.n_frames
    dcd_end_ps = float(data[-1, field_index["time"]])
    dcd_start_ps = dcd_end_ps - args.dcd_stride_ps * (n_frames - 1)

    representatives: dict[str, list[dict[str, float | int | str]]] = {}
    basin_summary: list[dict[str, float | str | dict[str, str]]] = []
    for basin in BASINS:
        mask = basin_mask(basin, angles)
        population = float(np.sum(weights[mask]))
        reps = choose_representatives(
            basin,
            fields,
            data,
            weights,
            dcd_start_ps,
            dcd_end_ps,
            args.dcd_stride_ps,
            args.replicas,
            args.min_separation_ps,
        )
        representatives[basin.name] = reps
        basin_summary.append(
            {
                "name": basin.name,
                "label": basin.label,
                "sectors": basin.sectors,
                "centers_deg": basin.centers_deg,
                "wtmeta_population": population,
            }
        )

    config = {
        "created": datetime.now().isoformat(timespec="seconds"),
        "source": str(args.source.resolve()),
        "colvar": str(args.colvar.resolve()),
        "dcd": str(args.dcd.resolve()),
        "topology_pdb": str(args.topology_pdb.resolve()),
        "temperature": args.temperature,
        "angle_fields": ANGLE_FIELDS,
        "replicas_per_basin": args.replicas,
        "ns_per_replica": args.ns,
        "steps_per_replica": int(round(args.ns * 1_000_000)),
        "dcd_start_ps": dcd_start_ps,
        "dcd_end_ps": dcd_end_ps,
        "dcd_stride_ps": args.dcd_stride_ps,
        "basins": basin_summary,
        "representatives": representatives,
        "covered_wtmeta_population": float(sum(item["wtmeta_population"] for item in basin_summary)),
    }
    (campaign / "config/basins.json").write_text(json.dumps(config, indent=2) + "\n")
    (campaign / "plumed/plumed_printonly.dat").write_text(plumed_print_text())
    for script_name, content in script_texts(args.ns, args.parallel_replicas).items():
        path = campaign / script_name
        path.write_text(content)
        path.chmod(0o755)

    build_seed_states(args, campaign, representatives)

    readme = [
        "# Anion AMOEBA Basin-Sampling Full Campaign",
        "",
        "Purpose: improve probability-density estimates for the anion monitored dihedrals by running unbiased AMOEBA replicas inside the major slow-CV basins identified from the final 150 ns WTMetaD FES.",
        "",
        f"- Basins: {len(BASINS)}",
        f"- Replicas per basin: {args.replicas}",
        f"- Length per replica: {args.ns:g} ns",
        f"- Total planned sampling: {len(BASINS) * args.replicas * args.ns:g} ns",
        f"- Covered WTMetaD population: {config['covered_wtmeta_population']:.3f}",
        "",
        "Launch:",
        "",
        "```bash",
        "cd " + str(campaign),
        "GPU0=1 GPU1=1 PARALLEL_REPLICAS=1 bash launch_nohup.sh",
        "```",
        "",
        "Analyze after completion:",
        "",
        "```bash",
        "cd " + str(campaign),
        "bash analyze_campaign.sh",
        "```",
    ]
    (campaign / "README.md").write_text("\n".join(readme) + "\n")
    print(campaign)
    print(f"covered_wtmeta_population={config['covered_wtmeta_population']:.6f}")
    for basin in basin_summary:
        print(f"{basin['name']}: population={float(basin['wtmeta_population']):.6f}")


if __name__ == "__main__":
    main()
