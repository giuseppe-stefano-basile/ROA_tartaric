#!/usr/bin/env python3
"""Set up OpenMM AMOEBA + PLUMED WTMetaD run trees."""

from __future__ import annotations

import argparse
import json
import shutil
import stat
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = REPO_ROOT / "runs/amoeba_openmm_plumed_wtmeta"
PARAM_ROOT = REPO_ROOT / "amoeba_parameterization"
ENV_DEFAULT = "amoeba-openmm-plumed"
WATER_PRM_DEFAULT = "/home/utente/Software/lammps/examples/amoeba/amoeba_water.prm"
ION_PRM_DEFAULT = "/home/utente/Software/lammps/examples/amoeba/amoeba_ubiquitin.prm"


def make_executable(path: Path) -> None:
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def write_text(path: Path, text: str, executable: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    if executable:
        make_executable(path)


def ns_to_steps(ns: float, dt_fs: float) -> int:
    return int(round(ns * 1_000_000.0 / dt_fs))


def ps_to_steps(ps: float, dt_fs: float) -> int:
    return int(round(ps * 1000.0 / dt_fs))


def load_config(species: str) -> dict:
    return json.loads((REPO_ROOT / "config/dihedrals.json").read_text())[species]


def plumed_wtmeta(species: str, temperature: float) -> str:
    config = load_config(species)
    monitor_names = list(config["monitor_dihedrals"])
    max_monitor_atom = max(
        atom
        for entry in config["monitor_dihedrals"].values()
        for atom in entry["fallback_atoms_gmx"]
    )
    lines = [
        f"# OpenMM AMOEBA + PLUMED WTMetaD for {species}.",
        "# Atom order must match config/dihedrals.json and the Poltype/TINKER system XYZ.",
        "# Bias only the slow PDF-relevant torsions: tau, gamma, gamma_prime.",
        "UNITS LENGTH=nm TIME=ps ENERGY=kj/mol",
        f"WHOLEMOLECULES ENTITY0=1-{max_monitor_atom}",
        "",
    ]
    for name in monitor_names:
        atoms = config["monitor_dihedrals"][name]["fallback_atoms_gmx"]
        lines.append(f"{name}: TORSION ATOMS={','.join(str(atom) for atom in atoms)}")
    lines.extend(
        [
            "",
            f"wt_tau: METAD ARG=tau PACE=1000 HEIGHT=0.4 SIGMA=0.2 BIASFACTOR=15.0 TEMP={temperature} FILE=HILLS_tau GRID_MIN=-pi GRID_MAX=pi GRID_BIN=720 CALC_RCT",
            f"wt_gamma: METAD ARG=gamma PACE=1000 HEIGHT=0.3 SIGMA=0.18 BIASFACTOR=12.0 TEMP={temperature} FILE=HILLS_gamma GRID_MIN=-pi GRID_MAX=pi GRID_BIN=720 CALC_RCT",
            f"wt_gamma_prime: METAD ARG=gamma_prime PACE=1000 HEIGHT=0.3 SIGMA=0.18 BIASFACTOR=12.0 TEMP={temperature} FILE=HILLS_gamma_prime GRID_MIN=-pi GRID_MAX=pi GRID_BIN=720 CALC_RCT",
            "",
        ]
    )
    print_args = monitor_names + [
        "wt_tau.bias",
        "wt_tau.rbias",
        "wt_tau.rct",
        "wt_gamma.bias",
        "wt_gamma.rbias",
        "wt_gamma.rct",
        "wt_gamma_prime.bias",
        "wt_gamma_prime.rbias",
        "wt_gamma_prime.rct",
    ]
    lines.append(f"PRINT STRIDE=500 ARG={','.join(print_args)} FILE=COLVAR")
    return "\n".join(lines) + "\n"


def plumed_printonly(species: str) -> str:
    config = load_config(species)
    monitor_names = list(config["monitor_dihedrals"])
    max_monitor_atom = max(
        atom
        for entry in config["monitor_dihedrals"].values()
        for atom in entry["fallback_atoms_gmx"]
    )
    lines = [
        f"# PLUMED print-only smoke test for {species}.",
        "UNITS LENGTH=nm TIME=ps ENERGY=kj/mol",
        f"WHOLEMOLECULES ENTITY0=1-{max_monitor_atom}",
        "",
    ]
    for name in monitor_names:
        atoms = config["monitor_dihedrals"][name]["fallback_atoms_gmx"]
        lines.append(f"{name}: TORSION ATOMS={','.join(str(atom) for atom in atoms)}")
    lines.extend(["", f"PRINT STRIDE=100 ARG={','.join(monitor_names)} FILE=COLVAR_PRINTONLY"])
    return "\n".join(lines) + "\n"


def common_sh(species: str, default_gpu: str, env_name: str) -> str:
    return f"""#!/usr/bin/env bash
set -euo pipefail

SPECIES="{species}"
ENV_NAME="${{ENV_NAME:-{env_name}}}"
CONDA_EXE="${{CONDA_EXE:-/home/utente/miniconda3/bin/conda}}"
GPU_ID="${{GPU_ID:-{default_gpu}}}"
OPENMM_DEVICE_INDEX="${{OPENMM_DEVICE_INDEX:-0}}"
OPENMM_PLATFORM="${{OPENMM_PLATFORM:-OpenCL}}"
TEMP="${{TEMP:-300.0}}"
NTOMP="${{NTOMP:-24}}"
export OMP_NUM_THREADS="${{OMP_NUM_THREADS:-$NTOMP}}"
export OPENMM_PLATFORM
unset PYTHONPATH
export PYTHONNOUSERSITE=1

PROJECT_ROOT="$(cd "$(dirname "${{BASH_SOURCE[0]}}")/../../.." && pwd)"
RUNNER="${{RUNNER:-$PROJECT_ROOT/scripts/run_openmm_amoeba_plumed.py}}"
CHECKER="${{CHECKER:-$PROJECT_ROOT/scripts/check_amoeba_openmm_inputs.py}}"
BOX_BUILDER="${{BOX_BUILDER:-$PROJECT_ROOT/scripts/build_amoeba_tinker_box.py}}"
PYTHON_CMD=("$CONDA_EXE" run --no-capture-output -n "$ENV_NAME" python)

pick_gpu() {{
  if command -v nvidia-smi >/dev/null 2>&1; then
    nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader,nounits \\
      | awk -F, '{{gsub(/ /,"",$1); gsub(/ /,"",$2); gsub(/ /,"",$3); print $1, $2, $3}}' \\
      | sort -k3,3n -k2,2n \\
      | awk 'NR==1 {{print $1}}'
  fi
}}

select_gpu() {{
  local selected="$GPU_ID"
  if [[ "$selected" == "auto" ]]; then
    selected="$(pick_gpu || true)"
  fi
  if [[ -n "$selected" ]]; then
    if [[ "$OPENMM_PLATFORM" == "OpenCL" ]]; then
      unset CUDA_VISIBLE_DEVICES
      export OPENMM_DEVICE_INDEX="$selected"
    else
      export CUDA_VISIBLE_DEVICES="$selected"
      export OPENMM_DEVICE_INDEX="${{OPENMM_DEVICE_INDEX:-0}}"
    fi
  fi
  export OPENMM_DEVICE_INDEX
}}

load_parameters() {{
  if [[ ! -f system/parameters.txt ]]; then
    echo "Missing system/parameters.txt. Build/import AMOEBA TINKER inputs first." >&2
    exit 2
  fi
  mapfile -t PARAMS < <(grep -vE '^\\s*(#|$)' system/parameters.txt)
  if [[ "${{#PARAMS[@]}}" -eq 0 ]]; then
    echo "system/parameters.txt contains no parameter files." >&2
    exit 2
  fi
}}

require_system() {{
  if [[ ! -f system/system.xyz ]]; then
    echo "Missing system/system.xyz. See system/README.md." >&2
    exit 2
  fi
  load_parameters
}}

run_stage() {{
  select_gpu
  "${{PYTHON_CMD[@]}}" "$RUNNER" "$@"
}}
"""


def validate_script(species: str) -> str:
    expected_charge = 0.0
    return f"""#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

require_system
mkdir -p validate
"${{PYTHON_CMD[@]}}" "$CHECKER" \\
  --species {species} \\
  --xyz system/system.xyz \\
  --parameters "${{PARAMS[@]}}" \\
  --expected-charge {expected_charge:.1f} \\
  --report validate/amoeba_input_report.md

echo "Validation complete: validate/amoeba_input_report.md"
"""


def build_system_script(species: str, source_pdb: Path, water_prm: str, ion_prm: str) -> str:
    config = load_config(species)
    solute_charge = int(config["charge"])
    default_extra = f'--parameter "{ion_prm}"' if species == "anion" else ""
    return f"""#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

SOLUTE_XYZ="${{SOLUTE_XYZ:-$PROJECT_ROOT/amoeba_parameterization/{species}/final.xyz}}"
SOLUTE_KEY="${{SOLUTE_KEY:-$PROJECT_ROOT/amoeba_parameterization/{species}/final.key}}"
SOURCE_PDB="${{SOURCE_PDB:-{source_pdb}}}"
WATER_PRM="${{WATER_PRM:-{water_prm}}}"
ION_PRM="${{ION_PRM:-{ion_prm}}}"

if [[ ! -f "$SOLUTE_XYZ" || ! -f "$SOLUTE_KEY" ]]; then
  echo "Missing Poltype2 output for {species}: $SOLUTE_XYZ and/or $SOLUTE_KEY" >&2
  echo "Expected isolated solute charge before neutralizing ions: {solute_charge}" >&2
  exit 2
fi

PARAMETER_ARGS=(--parameter "$SOLUTE_KEY" --parameter "$WATER_PRM")
if [[ "{species}" == "anion" ]]; then
  PARAMETER_ARGS+=(--parameter "$ION_PRM")
fi
if [[ -n "${{EXTRA_PARAMETERS:-}}" ]]; then
  read -r -a EXTRA_PARAMETER_ARRAY <<< "$EXTRA_PARAMETERS"
  for parameter in "${{EXTRA_PARAMETER_ARRAY[@]}}"; do
    PARAMETER_ARGS+=(--parameter "$parameter")
  done
fi

"${{PYTHON_CMD[@]}}" "$BOX_BUILDER" \\
  --species {species} \\
  --pdb "$SOURCE_PDB" \\
  --solute-xyz "$SOLUTE_XYZ" \\
  "${{PARAMETER_ARGS[@]}}" \\
  --out system/system.xyz \\
  --manifest system/parameters.txt \\
  --copy-parameters

echo "Built system/system.xyz and system/parameters.txt"
"""


def launch_equil_script() -> str:
    smoke_steps = ps_to_steps(10.0, 0.5)
    nvt_steps = ps_to_steps(100.0, 1.0)
    npt_steps = ns_to_steps(1.0, 1.0)
    return f"""#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

require_system
bash ./validate_amoeba_inputs.sh

mkdir -p em nvt_smoke nvt npt

run_stage \\
  --stage-name em \\
  --xyz system/system.xyz \\
  --parameters "${{PARAMS[@]}}" \\
  --outdir em \\
  --minimize \\
  --steps 0 \\
  --dt-fs 0.5 \\
  --temperature "$TEMP" \\
  --state-out state.xml

run_stage \\
  --stage-name nvt_smoke \\
  --xyz system/system.xyz \\
  --parameters "${{PARAMS[@]}}" \\
  --outdir nvt_smoke \\
  --input-state em/state.xml \\
  --plumed metad/plumed_printonly.dat \\
  --steps "${{SMOKE_STEPS:-{smoke_steps}}}" \\
  --dt-fs "${{SMOKE_DT_FS:-0.5}}" \\
  --temperature "$TEMP" \\
  --report-interval 500 \\
  --trajectory-interval 2000 \\
  --state-out state.xml

if [[ "${{STOP_AFTER_SMOKE:-0}}" == "1" ]]; then
  echo "STOP_AFTER_SMOKE=1 set; stopping after minimization + 10 ps NVT smoke test."
  exit 0
fi

run_stage \\
  --stage-name nvt \\
  --xyz system/system.xyz \\
  --parameters "${{PARAMS[@]}}" \\
  --outdir nvt \\
  --input-state nvt_smoke/state.xml \\
  --steps "${{NVT_STEPS:-{nvt_steps}}}" \\
  --dt-fs "${{DT_FS:-1.0}}" \\
  --temperature "$TEMP" \\
  --state-out state.xml

run_stage \\
  --stage-name npt \\
  --xyz system/system.xyz \\
  --parameters "${{PARAMS[@]}}" \\
  --outdir npt \\
  --input-state nvt/state.xml \\
  --npt \\
  --steps "${{NPT_STEPS:-{npt_steps}}}" \\
  --dt-fs "${{DT_FS:-1.0}}" \\
  --temperature "$TEMP" \\
  --state-out state.xml
"""


def launch_wtmeta_script(stage: str, steps_default: int, input_state_default: str) -> str:
    outdir = "metad_pilot" if stage == "pilot" else "metad"
    stage_name = "wtmeta_pilot" if stage == "pilot" else "wtmeta"
    env_steps = "PILOT_STEPS" if stage == "pilot" else "WTMETA_STEPS"
    return f"""#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

require_system
INPUT_STATE="${{INPUT_STATE:-{input_state_default}}}"
if [[ ! -f "$INPUT_STATE" ]]; then
  echo "Missing input state $INPUT_STATE. Run launch_equil.sh first." >&2
  exit 2
fi

mkdir -p {outdir}
PLUMED_SRC="metad/plumed_wtmeta.dat"
PLUMED_DST="{outdir}/plumed_wtmeta.dat"
if [[ "$PLUMED_SRC" != "$PLUMED_DST" ]]; then
  cp "$PLUMED_SRC" "$PLUMED_DST"
fi

run_stage \\
  --stage-name {stage_name} \\
  --xyz system/system.xyz \\
  --parameters "${{PARAMS[@]}}" \\
  --outdir {outdir} \\
  --input-state "$INPUT_STATE" \\
  --plumed "$PLUMED_DST" \\
  --steps "${{{env_steps}:-{steps_default}}}" \\
  --dt-fs "${{DT_FS:-1.0}}" \\
  --temperature "$TEMP" \\
  --state-out state.xml
"""


def analyze_script(species_title: str) -> str:
    return f"""#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

ENV_NAME="${{ENV_NAME:-{ENV_DEFAULT}}}"
CONDA_EXE="${{CONDA_EXE:-/home/utente/miniconda3/bin/conda}}"
PLUMED="${{PLUMED:-}}"
TEMP="${{TEMP:-300.0}}"
WTMETA_DIR="${{WTMETA_DIR:-metad}}"
ANALYSIS_PREFIX="${{ANALYSIS_PREFIX:-analysis}}"
SUMHILLS_STRIDE="${{SUMHILLS_STRIDE:-2500}}"
DIHEDRAL_BOOTSTRAP="${{DIHEDRAL_BOOTSTRAP:-1000}}"
DIHEDRAL_BLOCK_PS="${{DIHEDRAL_BLOCK_PS:-500}}"
PROJECT_ROOT="$(cd ../../.. && pwd)"
PLOT_FES="${{PLOT_FES:-$PROJECT_ROOT/scripts/plot_fes.py}}"
COLVAR_ANALYZER="${{COLVAR_ANALYZER:-$PROJECT_ROOT/scripts/analyze_refined_colvar.py}}"
PYTHON_CMD=("$CONDA_EXE" run --no-capture-output -n "$ENV_NAME" python)
if [[ -n "$PLUMED" ]]; then
  read -r -a PLUMED_CMD <<< "$PLUMED"
else
  PLUMED_CMD=("$CONDA_EXE" run --no-capture-output -n "$ENV_NAME" plumed)
fi

mkdir -p "$ANALYSIS_PREFIX/metad" "$ANALYSIS_PREFIX/dihedrals"
KT="$("${{PLUMED_CMD[@]}}" kt --temp "$TEMP" | awk '{{print $(NF-1)}}')"

for cv in tau gamma gamma_prime; do
  hills="$WTMETA_DIR/HILLS_$cv"
  if [[ ! -f "$hills" ]]; then
    echo "Skipping $cv: missing $hills" >&2
    continue
  fi
  "${{PLUMED_CMD[@]}}" sum_hills --hills "$hills" \\
    --outfile "$ANALYSIS_PREFIX/metad/${{cv}}_fes.dat" --mintozero --kt "$KT"
  "${{PLUMED_CMD[@]}}" sum_hills --hills "$hills" --stride "$SUMHILLS_STRIDE" \\
    --outfile "$ANALYSIS_PREFIX/metad/${{cv}}_fes_stride.dat" --mintozero --kt "$KT"
  if [[ -f "$PLOT_FES" ]]; then
    "${{PYTHON_CMD[@]}}" "$PLOT_FES" "$ANALYSIS_PREFIX/metad/${{cv}}_fes.dat" \\
      --stride-glob "$ANALYSIS_PREFIX/metad/${{cv}}_fes_stride.dat*.dat" \\
      --out "$ANALYSIS_PREFIX/metad/${{cv}}_fes.png" \\
      --convergence-out "$ANALYSIS_PREFIX/metad/${{cv}}_fes_convergence.png" \\
      --title "{species_title} AMOEBA WTMetaD $cv FES" \\
      --xlabel "$cv (deg)"
  fi
done

if [[ -f "$COLVAR_ANALYZER" && -f "$WTMETA_DIR/COLVAR" ]]; then
  "${{PYTHON_CMD[@]}}" "$COLVAR_ANALYZER" "$WTMETA_DIR/COLVAR" \\
    --outdir "$ANALYSIS_PREFIX/dihedrals" \\
    --temperature "$TEMP" \\
    --bootstrap "$DIHEDRAL_BOOTSTRAP" \\
    --block-ps "$DIHEDRAL_BLOCK_PS" \\
    --title "{species_title} AMOEBA WTMetaD dihedral sampling"
fi
"""


def species_readme(species: str, source_pdb: Path) -> str:
    return f"""# OpenMM AMOEBA + PLUMED WTMetaD: {species}

This directory is launch-ready after valid AMOEBA/TINKER inputs are present in
`system/`.

## Build The TINKER Box

After Poltype2 produces `amoeba_parameterization/{species}/final.xyz` and
`final.key`, build the solvated AMOEBA coordinate file:

```bash
ENV_NAME={ENV_DEFAULT} bash build_system_from_poltype.sh
```

This reuses coordinates from:

```text
{source_pdb}
```

Only coordinates are reused; OpenFF parameters are not reused.

## Validation And Launch

```bash
ENV_NAME={ENV_DEFAULT} bash validate_amoeba_inputs.sh
STOP_AFTER_SMOKE=1 GPU_ID=auto ENV_NAME={ENV_DEFAULT} bash launch_equil.sh
```

If the smoke test is stable:

```bash
GPU_ID=auto ENV_NAME={ENV_DEFAULT} bash launch_equil.sh
GPU_ID=auto ENV_NAME={ENV_DEFAULT} bash launch_pilot_wtmeta.sh
WTMETA_DIR=metad_pilot ANALYSIS_PREFIX=analysis/pilot ENV_NAME={ENV_DEFAULT} bash analyze_wtmeta.sh
```

Production:

```bash
GPU_ID=auto ENV_NAME={ENV_DEFAULT} bash launch_wtmeta.sh
ENV_NAME={ENV_DEFAULT} bash analyze_wtmeta.sh
```
"""


def system_readme(species: str) -> str:
    return f"""# AMOEBA/TINKER System Files: {species}

Expected files:

- `system.xyz`: TINKER XYZ with periodic box line.
- `parameters.txt`: one AMOEBA `.key`/`.prm` path per line.

The simplest route is:

```bash
cd {RUN_ROOT / species}
ENV_NAME={ENV_DEFAULT} bash build_system_from_poltype.sh
```

The builder assumes Poltype2 solute atom order matches `config/dihedrals.json`.
If Poltype2 reorders atoms, regenerate or manually remap before building.
"""


def root_readme() -> str:
    return f"""# OpenMM AMOEBA + PLUMED WTMetaD

This tree implements the AMOEBA WTMetaD route with OpenMM CUDA and
`openmm-plumed`. AMOEBA parameterization is intentionally a hard gate: no
production launcher runs until a valid TINKER/AMOEBA `system.xyz` and
parameter manifest pass validation.

## One-Time Environment Setup

Existing environments are not modified. Create the OpenMM+PLUMED clone:

```bash
cd {REPO_ROOT}
bash scripts/setup_amoeba_openmm_plumed_env.sh
```

Optional Poltype2 tool env:

```bash
bash scripts/setup_poltype2_amoeba_env.sh
```

## Parameterization

Prepared Poltype2 input folders are in:

```text
{PARAM_ROOT}/neutral
{PARAM_ROOT}/anion
```

Run neutral first. After Poltype2 produces `final.xyz` and `final.key`, build
and validate the solvated OpenMM AMOEBA input:

```bash
cd {PARAM_ROOT}/neutral
setsid bash -lc '/home/utente/miniconda3/bin/conda run --no-capture-output -n poltype2-amoeba python {REPO_ROOT}/tools/poltype2/PoltypeModules/poltype.py' > neutral_poltype.nohup.log 2>&1 < /dev/null &
```

```bash
cd {RUN_ROOT}/neutral
ENV_NAME={ENV_DEFAULT} bash build_system_from_poltype.sh
ENV_NAME={ENV_DEFAULT} bash validate_amoeba_inputs.sh
```

## Neutral Gate

```bash
cd {RUN_ROOT}/neutral
STOP_AFTER_SMOKE=1 GPU_ID=auto ENV_NAME={ENV_DEFAULT} bash launch_equil.sh
GPU_ID=auto ENV_NAME={ENV_DEFAULT} bash launch_equil.sh
GPU_ID=auto ENV_NAME={ENV_DEFAULT} bash launch_pilot_wtmeta.sh
WTMETA_DIR=metad_pilot ANALYSIS_PREFIX=analysis/pilot ENV_NAME={ENV_DEFAULT} bash analyze_wtmeta.sh
```

Only launch anion after neutral pilot outputs sane `COLVAR` and all
`HILLS_tau`, `HILLS_gamma`, and `HILLS_gamma_prime`.

## Nohup Wrappers

```bash
bash launch_neutral_smoke_nohup.sh
bash launch_neutral_pilot_nohup.sh
bash launch_neutral_nohup.sh
bash launch_anion_pilot_nohup.sh
bash launch_anion_nohup.sh
```
"""


def parameterization_readme(species: str) -> str:
    charge = load_config(species)["charge"]
    log_name = f"{species}_poltype.nohup.log"
    return f"""# AMOEBA Parameterization Input: {species}

Run `scripts/prepare_amoeba_poltype_inputs.py` to create the SDF and minimal
`poltype.ini` here. Then run Poltype2 from an isolated tool env.

Expected final files for the simulation builder:

- `final.xyz`
- `final.key`
- Poltype/OpenME diagnostics for QC review

Configured solute charge: `{charge}`.

Launch Poltype2 from this directory:

```bash
cd {PARAM_ROOT / species}
bash launch_poltype_nohup.sh
```
"""


def tinker_env_exports() -> str:
    tinker_bin = REPO_ROOT / "tools" / "tinker" / "source"
    return (
        f'TINKERDIR="${{TINKERDIR:-{tinker_bin}}}"\n'
        'export TINKERDIR\n'
        'export PATH="$TINKERDIR:$PATH"'
    )


def tinker_inline_exports() -> str:
    tinker_bin = REPO_ROOT / "tools" / "tinker" / "source"
    return (
        f'export TINKERDIR="${{TINKERDIR:-{tinker_bin}}}"; '
        'export PATH="$TINKERDIR:$PATH"; '
    )


def poltype_scratch_exports(species: str) -> str:
    scratch_dir = PARAM_ROOT / species / "scratch"
    return (
        f'mkdir -p "{scratch_dir}"\n'
        f'PSI_SCRATCH="${{PSI_SCRATCH:-{scratch_dir}}}"\n'
        "export PSI_SCRATCH"
    )


def poltype_scratch_inline_exports(species: str) -> str:
    scratch_dir = PARAM_ROOT / species / "scratch"
    return (
        f'mkdir -p "{scratch_dir}"; '
        f'export PSI_SCRATCH="${{PSI_SCRATCH:-{scratch_dir}}}"; '
    )


def poltype_launcher(species: str) -> str:
    return f"""#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
{tinker_env_exports()}
{poltype_scratch_exports(species)}
unset PYTHONPATH
export PYTHONNOUSERSITE=1
CONDA_EXE="${{CONDA_EXE:-/home/utente/miniconda3/bin/conda}}"
POLTYPE="${{POLTYPE:-{REPO_ROOT}/tools/poltype2/PoltypeModules/poltype.py}}"
exec "$CONDA_EXE" run --no-capture-output -n poltype2-amoeba python "$POLTYPE"
"""


def poltype_nohup_launcher(species: str) -> str:
    log = PARAM_ROOT / species / f"{species}_poltype.nohup.log"
    return f"""#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
setsid bash -lc '{tinker_inline_exports()}{poltype_scratch_inline_exports(species)}unset PYTHONPATH; export PYTHONNOUSERSITE=1; export CONDA_EXE="${{CONDA_EXE:-/home/utente/miniconda3/bin/conda}}"; export POLTYPE="${{POLTYPE:-{REPO_ROOT}/tools/poltype2/PoltypeModules/poltype.py}}"; exec "$CONDA_EXE" run --no-capture-output -n poltype2-amoeba python "$POLTYPE"' > {log} 2>&1 < /dev/null &
echo "$!"
echo "Log: {log}"
"""


def nohup_launcher(species: str, mode: str, gpu: str) -> str:
    workdir = RUN_ROOT / species
    if mode == "smoke":
        cmd = "STOP_AFTER_SMOKE=1 bash launch_equil.sh"
        log = RUN_ROOT / f"{species}_amoeba_smoke.nohup.log"
    elif mode == "pilot":
        cmd = "bash launch_equil.sh && bash launch_pilot_wtmeta.sh"
        log = RUN_ROOT / f"{species}_amoeba_pilot.nohup.log"
    else:
        cmd = "bash launch_wtmeta.sh"
        log = RUN_ROOT / f"{species}_amoeba_production.nohup.log"
    return f"""#!/usr/bin/env bash
set -euo pipefail
setsid bash -lc 'cd {workdir} && ENV_NAME={ENV_DEFAULT} GPU_ID={gpu} {cmd}' > {log} 2>&1 < /dev/null &
echo "$!"
echo "Log: {log}"
"""


def setup_species(args: argparse.Namespace, species: str, gpu: str) -> None:
    species_dir = args.out / species
    if args.force and species_dir.exists():
        shutil.rmtree(species_dir)
    for subdir in ["system", "validate", "em", "nvt_smoke", "nvt", "npt", "metad", "metad_pilot", "analysis"]:
        (species_dir / subdir).mkdir(parents=True, exist_ok=True)

    source_pdb = REPO_ROOT / "work/openff_sage_opc" / species / "starting_box.pdb"
    write_text(species_dir / "common.sh", common_sh(species, gpu, args.env_name), executable=True)
    write_text(species_dir / "validate_amoeba_inputs.sh", validate_script(species), executable=True)
    write_text(
        species_dir / "build_system_from_poltype.sh",
        build_system_script(species, source_pdb, args.water_prm, args.ion_prm),
        executable=True,
    )
    write_text(species_dir / "launch_equil.sh", launch_equil_script(), executable=True)
    write_text(
        species_dir / "launch_pilot_wtmeta.sh",
        launch_wtmeta_script("pilot", ns_to_steps(args.pilot_ns, args.dt_fs), "npt/state.xml"),
        executable=True,
    )
    write_text(
        species_dir / "launch_wtmeta.sh",
        launch_wtmeta_script("production", ns_to_steps(args.production_ns, args.dt_fs), "npt/state.xml"),
        executable=True,
    )
    write_text(species_dir / "analyze_wtmeta.sh", analyze_script(species.capitalize()), executable=True)
    write_text(species_dir / "metad/plumed_wtmeta.dat", plumed_wtmeta(species, args.temperature))
    write_text(species_dir / "metad/plumed_printonly.dat", plumed_printonly(species))
    write_text(species_dir / "README.md", species_readme(species, source_pdb))
    write_text(species_dir / "system/README.md", system_readme(species))

    param_dir = args.parameterization / species
    param_dir.mkdir(parents=True, exist_ok=True)
    readme = param_dir / "README.md"
    if not readme.exists() or args.force:
        write_text(readme, parameterization_readme(species))
    write_text(param_dir / "launch_poltype.sh", poltype_launcher(species), executable=True)
    write_text(param_dir / "launch_poltype_nohup.sh", poltype_nohup_launcher(species), executable=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUN_ROOT)
    parser.add_argument("--parameterization", type=Path, default=PARAM_ROOT)
    parser.add_argument("--env-name", default=ENV_DEFAULT)
    parser.add_argument("--temperature", type=float, default=300.0)
    parser.add_argument("--dt-fs", type=float, default=1.0)
    parser.add_argument("--pilot-ns", type=float, default=1.0)
    parser.add_argument("--production-ns", type=float, default=50.0)
    parser.add_argument("--water-prm", default=WATER_PRM_DEFAULT)
    parser.add_argument("--ion-prm", default=ION_PRM_DEFAULT)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    setup_species(args, "neutral", "1")
    setup_species(args, "anion", "1")
    write_text(args.out / "README.md", root_readme())
    write_text(args.out / "launch_neutral_smoke_nohup.sh", nohup_launcher("neutral", "smoke", "1"), executable=True)
    write_text(args.out / "launch_neutral_pilot_nohup.sh", nohup_launcher("neutral", "pilot", "1"), executable=True)
    write_text(args.out / "launch_neutral_nohup.sh", nohup_launcher("neutral", "production", "1"), executable=True)
    write_text(args.out / "launch_anion_pilot_nohup.sh", nohup_launcher("anion", "pilot", "1"), executable=True)
    write_text(args.out / "launch_anion_nohup.sh", nohup_launcher("anion", "production", "1"), executable=True)


if __name__ == "__main__":
    main()
