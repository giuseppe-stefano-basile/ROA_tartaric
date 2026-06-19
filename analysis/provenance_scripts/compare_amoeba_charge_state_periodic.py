#!/usr/bin/env python3
"""Periodic neutral-vs-anion AMOEBA biased-angle comparison."""

from __future__ import annotations

import argparse
import csv
import math
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
BIASED_CVS = ["tau", "gamma", "gamma_prime"]
HIST_WIDTH_DEG = 5.0
FES_GRID_DEG = np.arange(-180.0, 180.0, 0.5)

DEFAULT_PATHS = {
    "neutral_hist": REPO_ROOT
    / "runs/amoeba_openmm_plumed_wtmeta/neutral/analysis/final_convergence_150ns_20260520/dihedrals_5deg/colvar_dihedral_histograms.csv",
    "anion_hist": REPO_ROOT
    / "runs/amoeba_openmm_plumed_wtmeta/anion/analysis/production_150ns/dihedrals_5deg/colvar_dihedral_histograms.csv",
    "neutral_basin_hist": REPO_ROOT
    / "runs/amoeba_basin_sampling_full_20260525/neutral/analysis/combined_5deg/combined_dihedral_histograms.csv",
    "neutral_weights": REPO_ROOT
    / "runs/amoeba_openmm_plumed_wtmeta/neutral/analysis/final_convergence_150ns_20260520/weight_diagnostics.csv",
    "anion_weights": REPO_ROOT
    / "runs/amoeba_openmm_plumed_wtmeta/anion/analysis/production_150ns/weight_diagnostics.csv",
}

FES_PATHS = {
    "neutral": {
        "tau": REPO_ROOT
        / "runs/amoeba_openmm_plumed_wtmeta/neutral/analysis/final_convergence_150ns_20260520/fes/tau_latest_fes.dat",
        "gamma": REPO_ROOT
        / "runs/amoeba_openmm_plumed_wtmeta/neutral/analysis/final_convergence_150ns_20260520/fes/gamma_latest_fes.dat",
        "gamma_prime": REPO_ROOT
        / "runs/amoeba_openmm_plumed_wtmeta/neutral/analysis/final_convergence_150ns_20260520/fes/gamma_prime_latest_fes.dat",
    },
    "anion": {
        "tau": REPO_ROOT
        / "runs/amoeba_openmm_plumed_wtmeta/anion/analysis/production_150ns/metad/tau_fes.dat",
        "gamma": REPO_ROOT
        / "runs/amoeba_openmm_plumed_wtmeta/anion/analysis/production_150ns/metad/gamma_fes.dat",
        "gamma_prime": REPO_ROOT
        / "runs/amoeba_openmm_plumed_wtmeta/anion/analysis/production_150ns/metad/gamma_prime_fes.dat",
    },
}

BASINS = {
    "tau": {
        "trans_pm180": lambda x: (x >= 150.0) | (x < -150.0),
        "plus60": lambda x: (x >= 30.0) & (x < 90.0),
        "minus60": lambda x: (x >= -90.0) & (x < -30.0),
    },
    "gamma": {
        "plus24_like": lambda x: (x >= -30.0) & (x < 90.0),
        "minus140_like": lambda x: (x < -110.0) | (x >= 170.0),
        "near0": lambda x: np.abs(x) < 30.0,
    },
    "gamma_prime": {
        "plus24_like": lambda x: (x >= -30.0) & (x < 90.0),
        "minus140_like": lambda x: (x < -110.0) | (x >= 170.0),
        "near0": lambda x: np.abs(x) < 30.0,
    },
}

VERDICTS = {
    "tau": "not comparable: neutral is trans/+-180-like while anion is +60-like",
    "gamma": "partly comparable at basin level: anion is split between +24-like and -140-like basins",
    "gamma_prime": "charge-state dependent: both sample negative basins but anion keeps substantial +24-like density",
}


def wrap_deg(values: np.ndarray | float) -> np.ndarray | float:
    return (np.asarray(values) + 180.0) % 360.0 - 180.0


def circular_distance_deg(a: float, b: float) -> float:
    return float(abs(wrap_deg(a - b)))


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def load_histogram(path: Path, mode_value: str, mode_field: str) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    rows = read_csv_rows(path)
    data: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for cv in BIASED_CVS:
        subset = [
            row
            for row in rows
            if row["dihedral"] == cv and row.get(mode_field, "") == mode_value
        ]
        subset.sort(key=lambda row: float(row["angle_deg"]))
        if len(subset) != 72:
            raise ValueError(f"{path} {cv} has {len(subset)} bins, expected 72")
        x = np.asarray([float(row["angle_deg"]) for row in subset])
        y = np.asarray([float(row["density_per_deg"]) for row in subset])
        if not np.allclose(np.diff(x), HIST_WIDTH_DEG, atol=1.0e-8):
            raise ValueError(f"{path} {cv} does not have 5 degree spacing")
        if not np.isclose(x[0], -177.5) or not np.isclose(x[-1], 177.5):
            raise ValueError(f"{path} {cv} has unexpected bin centers")
        data[cv] = (x, y)
    return data


def load_fes(path: Path) -> tuple[np.ndarray, np.ndarray]:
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
    if not rows:
        raise ValueError(f"No FES rows in {path}")
    data = np.asarray(rows, dtype=float)
    y_col = fields.index("file.free") if "file.free" in fields else 1
    x_deg = np.rad2deg(data[:, 0])
    y = data[:, y_col]
    y = y - np.nanmin(y)
    return x_deg, y


def periodic_resample(x_deg: np.ndarray, y: np.ndarray, target_deg: np.ndarray) -> np.ndarray:
    u = (x_deg + 180.0) % 360.0
    order = np.argsort(u)
    u = u[order]
    y = y[order]
    u_ext = np.concatenate(([u[-1] - 360.0], u, [u[0] + 360.0]))
    y_ext = np.concatenate(([y[-1]], y, [y[0]]))
    target_u = (target_deg + 180.0) % 360.0
    out = np.interp(target_u, u_ext, y_ext)
    return out - np.nanmin(out)


def load_resampled_fes(fes_paths: dict[str, dict[str, Path]]) -> dict[str, dict[str, np.ndarray]]:
    data: dict[str, dict[str, np.ndarray]] = {"neutral": {}, "anion": {}}
    for species in ["neutral", "anion"]:
        for cv in BIASED_CVS:
            x, y = load_fes(fes_paths[species][cv])
            data[species][cv] = periodic_resample(x, y, FES_GRID_DEG)
    return data


def probability_from_density(density: np.ndarray) -> np.ndarray:
    p = np.clip(density * HIST_WIDTH_DEG, 0.0, None)
    total = np.sum(p)
    if total <= 0:
        raise ValueError("Histogram has zero total probability")
    return p / total


def distribution_overlap(p_density: np.ndarray, q_density: np.ndarray) -> float:
    return float(np.sum(np.minimum(p_density, q_density)) * HIST_WIDTH_DEG)


def js_distance_base2(p_density: np.ndarray, q_density: np.ndarray) -> float:
    p = probability_from_density(p_density)
    q = probability_from_density(q_density)
    m = 0.5 * (p + q)

    def kl(a: np.ndarray, b: np.ndarray) -> float:
        mask = a > 0
        return float(np.sum(a[mask] * np.log2(a[mask] / b[mask])))

    return float(math.sqrt(0.5 * kl(p, m) + 0.5 * kl(q, m)))


def population_from_density(x: np.ndarray, density: np.ndarray, mask: np.ndarray) -> float:
    return float(np.sum(density[mask]) * HIST_WIDTH_DEG)


def local_fes_min(x: np.ndarray, fes: np.ndarray, mask: np.ndarray) -> tuple[float, float]:
    if not np.any(mask):
        return float("nan"), float("nan")
    indices = np.where(mask)[0]
    selected = indices[np.argmin(fes[indices])]
    return float(x[selected]), float(fes[selected])


def closed_hist_xy(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return np.concatenate(([-182.5], x, [182.5])), np.concatenate(([y[-1]], y, [y[0]]))


def closed_fes_xy(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return np.concatenate((x, [180.0])), np.concatenate((y, [y[0]]))


def read_weight_diagnostics(path: Path) -> dict[str, float]:
    rows = read_csv_rows(path)
    row = rows[0]
    if "top_1pct_weight_fraction" in row:
        top1 = float(row["top_1pct_weight_fraction"])
        ess = float(row["ess"])
    else:
        top1 = float(row["top_1_percent_weight_mass"])
        ess = float(row["ess"])
    return {"ess": ess, "top1": top1}


def plot_distributions(
    out: Path,
    neutral: dict[str, tuple[np.ndarray, np.ndarray]],
    anion: dict[str, tuple[np.ndarray, np.ndarray]],
) -> None:
    fig, axes = plt.subplots(3, 1, figsize=(8.2, 9.0), sharex=True)
    for ax, cv in zip(axes, BIASED_CVS):
        nx, ny = closed_hist_xy(*neutral[cv])
        ax_x, ay = closed_hist_xy(*anion[cv])
        ax.plot(nx, ny, color="#2563eb", lw=2.0, label="neutral WTMetaD reweighted")
        ax.plot(ax_x, ay, color="#dc2626", lw=2.0, label="anion WTMetaD reweighted")
        ax.axvline(-180, color="#9ca3af", lw=0.8, ls=":")
        ax.axvline(180, color="#9ca3af", lw=0.8, ls=":")
        ax.set_title(cv)
        ax.set_ylabel("density / deg")
        ax.set_xlim(-180, 180)
        ax.set_xticks(np.arange(-180, 181, 60))
        ax.grid(True, color="#d1d5db", lw=0.6, alpha=0.75)
    axes[0].legend(frameon=False)
    axes[-1].set_xlabel("angle (deg), periodic boundary at +/-180")
    fig.suptitle("AMOEBA biased-angle reweighted distributions, 5 deg periodic bins")
    fig.tight_layout()
    fig.savefig(out / "biased_angle_distributions_periodic_5deg.png", dpi=240)
    plt.close(fig)


def plot_supplemental_basin(
    out: Path,
    neutral_basin: dict[str, tuple[np.ndarray, np.ndarray]],
    anion: dict[str, tuple[np.ndarray, np.ndarray]],
) -> None:
    fig, axes = plt.subplots(3, 1, figsize=(8.2, 9.0), sharex=True)
    for ax, cv in zip(axes, BIASED_CVS):
        nx, ny = closed_hist_xy(*neutral_basin[cv])
        ax_x, ay = closed_hist_xy(*anion[cv])
        ax.plot(nx, ny, color="#2563eb", lw=2.0, label="neutral basin-adjusted")
        ax.plot(ax_x, ay, color="#dc2626", lw=2.0, label="anion WTMetaD reweighted")
        ax.axvline(-180, color="#9ca3af", lw=0.8, ls=":")
        ax.axvline(180, color="#9ca3af", lw=0.8, ls=":")
        ax.set_title(cv)
        ax.set_ylabel("density / deg")
        ax.set_xlim(-180, 180)
        ax.set_xticks(np.arange(-180, 181, 60))
        ax.grid(True, color="#d1d5db", lw=0.6, alpha=0.75)
    axes[0].legend(frameon=False)
    axes[-1].set_xlabel("angle (deg), periodic boundary at +/-180")
    fig.suptitle("Supplemental neutral basin-adjusted vs anion WTMetaD, 5 deg periodic bins")
    fig.tight_layout()
    fig.savefig(out / "neutral_basin_adjusted_vs_anion_wtmeta_periodic_5deg.png", dpi=240)
    plt.close(fig)


def plot_fes(out: Path, fes: dict[str, dict[str, np.ndarray]]) -> None:
    fig, axes = plt.subplots(3, 1, figsize=(8.2, 9.0), sharex=True)
    for ax, cv in zip(axes, BIASED_CVS):
        nx, ny = closed_fes_xy(FES_GRID_DEG, fes["neutral"][cv])
        ax_x, ay = closed_fes_xy(FES_GRID_DEG, fes["anion"][cv])
        ax.plot(nx, ny, color="#2563eb", lw=2.0, label="neutral HILLS FES")
        ax.plot(ax_x, ay, color="#dc2626", lw=2.0, label="anion HILLS FES")
        ax.axvline(-180, color="#9ca3af", lw=0.8, ls=":")
        ax.axvline(180, color="#9ca3af", lw=0.8, ls=":")
        ax.set_title(cv)
        ax.set_ylabel("FES (kJ/mol)")
        ax.set_xlim(-180, 180)
        ax.set_xticks(np.arange(-180, 181, 60))
        ax.grid(True, color="#d1d5db", lw=0.6, alpha=0.75)
    axes[0].legend(frameon=False)
    axes[-1].set_xlabel("angle (deg), common 0.5 deg periodic grid")
    fig.suptitle("AMOEBA biased-angle HILLS FES on common periodic grid")
    fig.tight_layout()
    fig.savefig(out / "biased_angle_fes_periodic_common_grid.png", dpi=240)
    plt.close(fig)


def write_manifest(
    out: Path,
    generated: list[Path],
    paths: dict[str, Path],
    fes_paths: dict[str, dict[str, Path]],
) -> None:
    sources = [
        paths["neutral_hist"],
        paths["anion_hist"],
        paths["neutral_basin_hist"],
        paths["neutral_weights"],
        paths["anion_weights"],
        *[fes_paths["neutral"][cv] for cv in BIASED_CVS],
        *[fes_paths["anion"][cv] for cv in BIASED_CVS],
    ]
    lines = ["# Manifest", "", "## Sources", ""]
    for source in sources:
        lines.append(f"- `{source.relative_to(REPO_ROOT)}`")
    lines.extend(["", "## Generated Artifacts", ""])
    for artifact in generated:
        lines.append(f"- `{artifact.relative_to(out)}`")
    (out / "MANIFEST.md").write_text("\n".join(lines) + "\n")


def write_readme(
    out: Path,
    neutral_weights: dict[str, float],
    anion_weights: dict[str, float],
    comparison_rows: list[dict[str, object]],
    population_rows: list[dict[str, object]],
) -> None:
    comparison_by_cv = {str(row["cv"]): row for row in comparison_rows}
    population_by_key = {
        (str(row["source"]), str(row["cv"]), str(row["basin"])): float(row["population"])
        for row in population_rows
    }

    def percent(source: str, cv: str, basin: str) -> str:
        return f"{100.0 * population_by_key[(source, cv, basin)]:.1f}%"

    metric_lines = [
        "| CV | FES minima, neutral / anion | Circular FES separation | Density overlap | JS distance |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for cv in BIASED_CVS:
        row = comparison_by_cv[cv]
        metric_lines.append(
            "| "
            f"`{cv}` | "
            f"{float(row['neutral_fes_min_deg']):.1f} deg / {float(row['anion_fes_min_deg']):.1f} deg | "
            f"{float(row['fes_min_circular_separation_deg']):.1f} deg | "
            f"{float(row['density_overlap_coefficient']):.3f} | "
            f"{float(row['jensen_shannon_distance_base2']):.3f} |"
        )

    population_lines = [
        "| CV | Neutral WTMetaD key populations | Anion WTMetaD key populations |",
        "| --- | --- | --- |",
        (
            "| `tau` | "
            f"trans +/-180: {percent('neutral_wtmeta_reweighted', 'tau', 'trans_pm180')}; "
            f"+60: {percent('neutral_wtmeta_reweighted', 'tau', 'plus60')} | "
            f"trans +/-180: {percent('anion_wtmeta_reweighted', 'tau', 'trans_pm180')}; "
            f"+60: {percent('anion_wtmeta_reweighted', 'tau', 'plus60')} |"
        ),
        (
            "| `gamma` | "
            f"+24-like: {percent('neutral_wtmeta_reweighted', 'gamma', 'plus24_like')}; "
            f"-140-like: {percent('neutral_wtmeta_reweighted', 'gamma', 'minus140_like')} | "
            f"+24-like: {percent('anion_wtmeta_reweighted', 'gamma', 'plus24_like')}; "
            f"-140-like: {percent('anion_wtmeta_reweighted', 'gamma', 'minus140_like')} |"
        ),
        (
            "| `gamma_prime` | "
            f"+24-like: {percent('neutral_wtmeta_reweighted', 'gamma_prime', 'plus24_like')}; "
            f"-140-like: {percent('neutral_wtmeta_reweighted', 'gamma_prime', 'minus140_like')} | "
            f"+24-like: {percent('anion_wtmeta_reweighted', 'gamma_prime', 'plus24_like')}; "
            f"-140-like: {percent('anion_wtmeta_reweighted', 'gamma_prime', 'minus140_like')} |"
        ),
    ]

    text = f"""# Periodic Neutral-vs-Anion AMOEBA Biased-Angle Comparison

This folder compares neutral and anion AMOEBA WTMetaD results for the biased dihedrals `tau`, `gamma`, and `gamma_prime`.
All metrics and plots treat the angles as periodic variables, so `-180` and `+180` degrees are adjacent.

## Main Conclusion

- `tau` is not comparable between charge states: neutral is trans-like near `+/-180 deg`, while anion is near `+60 deg`. Periodic wrapping does not remove this difference.
- `gamma` is partly comparable only at basin level: neutral favors the negative `-120/-140` side, while anion is nearly split between `+24`-like and `-140`-like basins.
- `gamma_prime` is closer than `tau` but still charge-state dependent: neutral is near `-116 deg`; anion HILLS FES favors about `-140 deg`, while the reweighted density retains substantial `+24`-like population.

## Quantitative Summary

{chr(10).join(metric_lines)}

The population windows are wrap-safe. For example, the `tau` trans population combines both `angle >= 150 deg` and `angle < -150 deg`.

{chr(10).join(population_lines)}

## Reliability Caveats

- Neutral WTMetaD-only density is weight-limited: ESS {neutral_weights['ess']:.1f}, top 1% weight mass {100.0 * neutral_weights['top1']:.1f}%.
- Anion WTMetaD density is healthier: ESS {anion_weights['ess']:.1f}, top 1% weight mass {100.0 * anion_weights['top1']:.1f}%.
- HILLS-based FES basin identities are more reliable than fine density-derived FES peak heights, especially for neutral.
- The neutral basin-adjusted plot is supplemental because the anion basin-sampling campaign did not complete.

## Files

- `biased_angle_distributions_periodic_5deg.png`
- `biased_angle_fes_periodic_common_grid.png`
- `neutral_basin_adjusted_vs_anion_wtmeta_periodic_5deg.png`
- `periodic_comparison_metrics.csv`
- `fes_basin_minima_periodic.csv`
- `distribution_population_periodic.csv`
- `MANIFEST.md`
"""
    (out / "README.md").write_text(text)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out",
        type=Path,
        default=REPO_ROOT / "presentable_results/amoeba_neutral_anion_periodic_biased_angles_20260610",
    )
    parser.add_argument("--neutral-hist", type=Path, default=DEFAULT_PATHS["neutral_hist"])
    parser.add_argument("--anion-hist", type=Path, default=DEFAULT_PATHS["anion_hist"])
    parser.add_argument("--neutral-basin-hist", type=Path, default=DEFAULT_PATHS["neutral_basin_hist"])
    parser.add_argument("--neutral-weights", type=Path, default=DEFAULT_PATHS["neutral_weights"])
    parser.add_argument("--anion-weights", type=Path, default=DEFAULT_PATHS["anion_weights"])
    parser.add_argument(
        "--neutral-fes-dir",
        type=Path,
        default=REPO_ROOT
        / "runs/amoeba_openmm_plumed_wtmeta/neutral/analysis/final_convergence_150ns_20260520/fes",
    )
    parser.add_argument(
        "--anion-fes-dir",
        type=Path,
        default=REPO_ROOT / "runs/amoeba_openmm_plumed_wtmeta/anion/analysis/production_150ns/metad",
    )
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)

    paths = {
        "neutral_hist": args.neutral_hist.resolve(),
        "anion_hist": args.anion_hist.resolve(),
        "neutral_basin_hist": args.neutral_basin_hist.resolve(),
        "neutral_weights": args.neutral_weights.resolve(),
        "anion_weights": args.anion_weights.resolve(),
    }

    def fes_path(directory: Path, cv: str, preferred: str) -> Path:
        candidates = [
            directory / preferred.format(cv=cv),
            directory / f"{cv}_latest_fes.dat",
            directory / f"{cv}_fes.dat",
        ]
        for candidate in candidates:
            if candidate.exists():
                return candidate.resolve()
        raise FileNotFoundError(f"No FES file for {cv} in {directory}")

    neutral_fes_dir = args.neutral_fes_dir.resolve()
    anion_fes_dir = args.anion_fes_dir.resolve()
    fes_paths = {
        "neutral": {
            cv: fes_path(neutral_fes_dir, cv, "{cv}_latest_fes.dat") for cv in BIASED_CVS
        },
        "anion": {cv: fes_path(anion_fes_dir, cv, "{cv}_fes.dat") for cv in BIASED_CVS},
    }

    neutral_hist = load_histogram(paths["neutral_hist"], "reweighted", "mode")
    anion_hist = load_histogram(paths["anion_hist"], "reweighted", "mode")
    neutral_basin_hist = load_histogram(
        paths["neutral_basin_hist"], "coverage_adjusted", "distribution"
    )
    fes = load_resampled_fes(fes_paths)
    neutral_weights = read_weight_diagnostics(paths["neutral_weights"])
    anion_weights = read_weight_diagnostics(paths["anion_weights"])

    comparison_rows: list[dict[str, object]] = []
    population_rows: list[dict[str, object]] = []
    basin_min_rows: list[dict[str, object]] = []

    for cv in BIASED_CVS:
        nx, nd = neutral_hist[cv]
        ax, ad = anion_hist[cv]
        if not np.allclose(nx, ax):
            raise ValueError(f"Histogram bin mismatch for {cv}")
        n_fes = fes["neutral"][cv]
        a_fes = fes["anion"][cv]
        n_fes_min_angle = float(FES_GRID_DEG[np.argmin(n_fes)])
        a_fes_min_angle = float(FES_GRID_DEG[np.argmin(a_fes)])
        n_density_mode = float(nx[np.argmax(nd)])
        a_density_mode = float(ax[np.argmax(ad)])
        comparison_rows.append(
            {
                "cv": cv,
                "neutral_fes_min_deg": n_fes_min_angle,
                "anion_fes_min_deg": a_fes_min_angle,
                "fes_min_circular_separation_deg": circular_distance_deg(n_fes_min_angle, a_fes_min_angle),
                "neutral_density_mode_deg": n_density_mode,
                "anion_density_mode_deg": a_density_mode,
                "density_mode_circular_separation_deg": circular_distance_deg(n_density_mode, a_density_mode),
                "density_overlap_coefficient": distribution_overlap(nd, ad),
                "jensen_shannon_distance_base2": js_distance_base2(nd, ad),
                "neutral_ess": neutral_weights["ess"],
                "anion_ess": anion_weights["ess"],
                "neutral_top1_weight_mass": neutral_weights["top1"],
                "anion_top1_weight_mass": anion_weights["top1"],
                "verdict": VERDICTS[cv],
            }
        )

        for source, data in [
            ("neutral_wtmeta_reweighted", neutral_hist),
            ("anion_wtmeta_reweighted", anion_hist),
            ("neutral_basin_adjusted_supplemental", neutral_basin_hist),
        ]:
            x, density = data[cv]
            for basin, mask_fn in BASINS[cv].items():
                population_rows.append(
                    {
                        "source": source,
                        "cv": cv,
                        "basin": basin,
                        "population": population_from_density(x, density, mask_fn(x)),
                    }
                )

        for species in ["neutral", "anion"]:
            profile = fes[species][cv]
            for basin, mask_fn in BASINS[cv].items():
                angle, value = local_fes_min(FES_GRID_DEG, profile, mask_fn(FES_GRID_DEG))
                basin_min_rows.append(
                    {
                        "source": f"{species}_hills_fes",
                        "cv": cv,
                        "basin": basin,
                        "min_angle_deg": angle,
                        "relative_fes_kj_mol": value,
                    }
                )

    plot_distributions(out, neutral_hist, anion_hist)
    plot_supplemental_basin(out, neutral_basin_hist, anion_hist)
    plot_fes(out, fes)

    generated = [
        out / "periodic_comparison_metrics.csv",
        out / "fes_basin_minima_periodic.csv",
        out / "distribution_population_periodic.csv",
        out / "biased_angle_distributions_periodic_5deg.png",
        out / "biased_angle_fes_periodic_common_grid.png",
        out / "neutral_basin_adjusted_vs_anion_wtmeta_periodic_5deg.png",
        out / "source_neutral_wtmeta_reweighted_histograms_5deg.csv",
        out / "source_anion_wtmeta_reweighted_histograms_5deg.csv",
        out / "source_neutral_basin_adjusted_histograms_5deg.csv",
        out / "README.md",
        out / "MANIFEST.md",
    ]
    write_csv(out / "periodic_comparison_metrics.csv", comparison_rows)
    write_csv(out / "fes_basin_minima_periodic.csv", basin_min_rows)
    write_csv(out / "distribution_population_periodic.csv", population_rows)

    shutil.copy2(
        paths["neutral_hist"],
        out / "source_neutral_wtmeta_reweighted_histograms_5deg.csv",
    )
    shutil.copy2(
        paths["anion_hist"],
        out / "source_anion_wtmeta_reweighted_histograms_5deg.csv",
    )
    shutil.copy2(
        paths["neutral_basin_hist"],
        out / "source_neutral_basin_adjusted_histograms_5deg.csv",
    )
    write_readme(out, neutral_weights, anion_weights, comparison_rows, population_rows)
    write_manifest(out, generated, paths, fes_paths)

    print(out)


if __name__ == "__main__":
    main()
