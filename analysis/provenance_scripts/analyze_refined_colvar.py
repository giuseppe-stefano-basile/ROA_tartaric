#!/usr/bin/env python3
"""Analyze refined WTMetaD COLVAR files with metadynamics reweighting."""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


EXCLUDED_SUFFIXES = (".bias", ".rbias", ".rct", ".work", ".acc", ".maxbias", ".transbias")


@dataclass
class Colvar:
    fields: list[str]
    data: np.ndarray


def load_colvar(path: Path) -> Colvar:
    fields: list[str] = []
    rows: list[list[float]] = []
    for line in path.read_text().splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("#! FIELDS"):
            fields = stripped.split()[2:]
            continue
        if stripped.startswith("#"):
            continue
        rows.append([float(value) for value in stripped.split()])
    if not fields:
        raise ValueError(f"No '#! FIELDS' header found in {path}")
    if not rows:
        raise ValueError(f"No data rows found in {path}")
    data = np.asarray(rows, dtype=float)
    if data.shape[1] != len(fields):
        raise ValueError(f"{path} has {data.shape[1]} columns but {len(fields)} fields")
    return Colvar(fields=fields, data=data)


def wrap_deg(values: np.ndarray | float) -> np.ndarray | float:
    return (np.asarray(values) + 180.0) % 360.0 - 180.0


def angle_fields(fields: list[str]) -> list[str]:
    return [field for field in fields if field != "time" and not field.endswith(EXCLUDED_SUFFIXES)]


def normalized_weights(logw: np.ndarray) -> np.ndarray:
    shifted = logw - np.nanmax(logw)
    weights = np.exp(shifted)
    total = np.nansum(weights)
    if not np.isfinite(total) or total <= 0:
        return np.ones_like(logw) / len(logw)
    return weights / total


def effective_sample_size(weights: np.ndarray) -> float:
    return float(1.0 / np.sum(np.square(weights)))


def circular_mean_deg(values: np.ndarray, weights: np.ndarray | None = None) -> float:
    radians = np.deg2rad(values)
    if weights is None:
        weights = np.ones_like(values) / len(values)
    weights = weights / np.sum(weights)
    mean = math.degrees(
        math.atan2(np.sum(weights * np.sin(radians)), np.sum(weights * np.cos(radians)))
    )
    return float(wrap_deg(mean))


def resultant_length(values: np.ndarray, weights: np.ndarray | None = None) -> float:
    radians = np.deg2rad(values)
    if weights is None:
        weights = np.ones_like(values) / len(values)
    weights = weights / np.sum(weights)
    return float(np.hypot(np.sum(weights * np.cos(radians)), np.sum(weights * np.sin(radians))))


def circular_std_deg(values: np.ndarray, weights: np.ndarray | None = None) -> float:
    r = max(resultant_length(values, weights), 1.0e-12)
    return float(np.rad2deg(np.sqrt(-2.0 * np.log(r))))


def population(values: np.ndarray, name: str, weights: np.ndarray | None = None) -> float:
    if name == "trans":
        mask = (values >= 120.0) | (values < -120.0)
    elif name == "gminus":
        mask = (values >= -120.0) & (values < 0.0)
    elif name == "gplus":
        mask = (values >= 0.0) & (values < 120.0)
    elif name == "minus_trans":
        mask = values < -120.0
    elif name == "plus_trans":
        mask = values >= 120.0
    elif name == "abs_ge_150":
        mask = np.abs(values) >= 150.0
    else:
        raise ValueError(name)
    if weights is None:
        return float(np.mean(mask))
    weights = weights / np.sum(weights)
    return float(np.sum(weights[mask]))


def weighted_hist(values: np.ndarray, bins: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    counts, _ = np.histogram(values, bins=bins, weights=weights)
    width = float(np.diff(bins)[0])
    total = float(np.sum(counts))
    if total <= 0:
        return np.zeros(len(bins) - 1)
    return counts / total / width


def make_block_indices(time_ps: np.ndarray, block_ps: float) -> list[np.ndarray]:
    if len(time_ps) < 2:
        return [np.arange(len(time_ps))]
    dt = float(np.nanmedian(np.diff(time_ps)))
    if not np.isfinite(dt) or dt <= 0:
        dt = 1.0
    block_len = max(1, int(round(block_ps / dt)))
    return [np.arange(start, min(start + block_len, len(time_ps))) for start in range(0, len(time_ps), block_len)]


def bootstrap_indices(
    blocks: list[np.ndarray], n_frames: int, n_bootstrap: int, rng: np.random.Generator
) -> list[np.ndarray]:
    samples: list[np.ndarray] = []
    for _ in range(n_bootstrap):
        chosen = rng.integers(0, len(blocks), size=len(blocks))
        sample = np.concatenate([blocks[index] for index in chosen])[:n_frames]
        samples.append(sample)
    return samples


def ci(values: np.ndarray) -> tuple[float, float]:
    low, high = np.nanpercentile(values, [2.5, 97.5])
    return float(low), float(high)


def circular_ci(center: float, boot_means: np.ndarray) -> tuple[float, float]:
    deltas = wrap_deg(boot_means - center)
    low, high = ci(deltas)
    return float(center + low), float(center + high)


def summarize_one(
    name: str,
    values: np.ndarray,
    time_ps: np.ndarray,
    weights: np.ndarray | None,
    samples: list[np.ndarray],
    bins: np.ndarray,
) -> tuple[dict[str, float | int | str], list[dict[str, float | str]]]:
    use_weights = weights is not None
    local_weights = weights if weights is not None else np.ones_like(values) / len(values)
    mean = circular_mean_deg(values, local_weights)
    boot_means = []
    for sample in samples:
        sample_weights = local_weights[sample] if use_weights else None
        if sample_weights is not None:
            sample_weights = sample_weights / np.sum(sample_weights)
        boot_means.append(circular_mean_deg(values[sample], sample_weights))
    mean_low, mean_high = circular_ci(mean, np.asarray(boot_means))

    row: dict[str, float | int | str] = {
        "dihedral": name,
        "mode": "reweighted" if use_weights else "sampled",
        "n_frames": len(values),
        "t_start_ps": float(time_ps[0]),
        "t_stop_ps": float(time_ps[-1]),
        "circular_mean_deg": mean,
        "circular_mean_ci_low_deg": mean_low,
        "circular_mean_ci_high_deg": mean_high,
        "circular_std_deg": circular_std_deg(values, local_weights),
        "effective_sample_size": effective_sample_size(local_weights) if use_weights else float(len(values)),
    }
    for pop_name in ["trans", "gminus", "gplus", "minus_trans", "plus_trans", "abs_ge_150"]:
        estimate = population(values, pop_name, local_weights)
        boot_estimates = []
        for sample in samples:
            sample_weights = local_weights[sample] if use_weights else None
            if sample_weights is not None:
                sample_weights = sample_weights / np.sum(sample_weights)
            boot_estimates.append(population(values[sample], pop_name, sample_weights))
        low, high = ci(np.asarray(boot_estimates))
        row[f"p_{pop_name}"] = estimate
        row[f"p_{pop_name}_ci_low"] = low
        row[f"p_{pop_name}_ci_high"] = high

    hist = weighted_hist(values, bins, local_weights if use_weights else None)
    boot_hist = []
    for sample in samples:
        sample_weights = local_weights[sample] if use_weights else None
        if sample_weights is not None:
            sample_weights = sample_weights / np.sum(sample_weights)
        boot_hist.append(weighted_hist(values[sample], bins, sample_weights))
    boot_hist_array = np.asarray(boot_hist)
    hist_low = np.nanpercentile(boot_hist_array, 2.5, axis=0)
    hist_high = np.nanpercentile(boot_hist_array, 97.5, axis=0)
    centers = 0.5 * (bins[:-1] + bins[1:])
    hist_rows = [
        {
            "dihedral": name,
            "mode": "reweighted" if use_weights else "sampled",
            "angle_deg": float(angle),
            "density_per_deg": float(density),
            "density_ci_low": float(low),
            "density_ci_high": float(high),
        }
        for angle, density, low, high in zip(centers, hist, hist_low, hist_high)
    ]
    return row, hist_rows


def write_csv(path: Path, rows: list[dict[str, float | int | str]]) -> None:
    if not rows:
        return
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def plot_distributions(
    hist_rows: list[dict[str, float | str]],
    names: list[str],
    out: Path,
    title: str,
    mode: str,
) -> None:
    rows_by_name: dict[str, list[dict[str, float | str]]] = {name: [] for name in names}
    for row in hist_rows:
        if row["mode"] == mode:
            rows_by_name[str(row["dihedral"])].append(row)
    ncols = 2 if len(names) > 1 else 1
    nrows = int(math.ceil(len(names) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(7.6, 2.8 * nrows), squeeze=False)
    for ax, name in zip(axes.ravel(), names):
        rows = rows_by_name[name]
        x = np.asarray([float(row["angle_deg"]) for row in rows])
        y = np.asarray([float(row["density_per_deg"]) for row in rows])
        low = np.asarray([float(row["density_ci_low"]) for row in rows])
        high = np.asarray([float(row["density_ci_high"]) for row in rows])
        ax.fill_between(x, low, high, color="#86efac" if mode == "reweighted" else "#93c5fd", alpha=0.35, linewidth=0)
        ax.plot(x, y, color="#14532d" if mode == "reweighted" else "#1f2937", lw=1.8)
        ax.set_title(name)
        ax.set_xlim(-180, 180)
        ax.set_xticks(np.arange(-180, 181, 60))
        ax.set_xlabel("angle (deg)")
        ax.set_ylabel("density")
        ax.grid(True, color="#d1d5db", linewidth=0.6, alpha=0.7)
    for ax in axes.ravel()[len(names) :]:
        ax.axis("off")
    fig.suptitle(f"{title} {mode}")
    fig.tight_layout()
    fig.savefig(out, dpi=220)
    plt.close(fig)


def plot_timeseries(
    angles: dict[str, np.ndarray],
    time_ps: np.ndarray,
    out: Path,
    title: str,
) -> None:
    names = list(angles)
    fig, axes = plt.subplots(len(names), 1, figsize=(8.0, max(2.1, 1.8 * len(names))), sharex=True, squeeze=False)
    for ax, name in zip(axes.ravel(), names):
        ax.plot(time_ps, angles[name], color="#334155", lw=0.75)
        ax.set_ylabel(name)
        ax.set_ylim(-185, 185)
        ax.set_yticks([-180, -90, 0, 90, 180])
        ax.grid(True, color="#d1d5db", linewidth=0.5, alpha=0.6)
    axes.ravel()[-1].set_xlabel("time (ps)")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(out, dpi=220)
    plt.close(fig)


def plot_fes_from_hist(hist_rows: list[dict[str, float | str]], names: list[str], outdir: Path, temperature: float) -> None:
    kt = 0.00831446261815324 * temperature
    for name in names:
        rows = [row for row in hist_rows if row["mode"] == "reweighted" and row["dihedral"] == name]
        if not rows:
            continue
        angle = np.asarray([float(row["angle_deg"]) for row in rows])
        density = np.asarray([max(float(row["density_per_deg"]), 1.0e-300) for row in rows])
        fes = -kt * np.log(density)
        fes -= np.nanmin(fes)
        with (outdir / f"{name}_reweighted_fes.dat").open("w") as handle:
            handle.write("# angle_deg free_energy_kj_mol\n")
            for x, y in zip(angle, fes):
                handle.write(f"{x:14.6f} {y:14.8f}\n")
        fig, ax = plt.subplots(figsize=(7.2, 4.2))
        ax.plot(angle, fes, color="#14532d", lw=2.2)
        ax.set_xlim(-180, 180)
        ax.set_xticks(np.arange(-180, 181, 60))
        ax.set_xlabel(f"{name} (deg)")
        ax.set_ylabel("Free energy (kJ/mol)")
        ax.set_title(f"{name} reweighted FES")
        ax.grid(True, color="#d1d5db", linewidth=0.7, alpha=0.7)
        fig.tight_layout()
        fig.savefig(outdir / f"{name}_reweighted_fes.png", dpi=220)
        plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("colvar", type=Path)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--temperature", type=float, default=300.0)
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--block-ps", type=float, default=500.0)
    parser.add_argument("--bins", type=int, default=144)
    parser.add_argument("--seed", type=int, default=20260509)
    parser.add_argument("--title", default="Refined WTMetaD dihedral sampling")
    args = parser.parse_args()

    colvar = load_colvar(args.colvar)
    args.outdir.mkdir(parents=True, exist_ok=True)
    field_index = {name: index for index, name in enumerate(colvar.fields)}
    time_ps = colvar.data[:, field_index["time"]]
    names = angle_fields(colvar.fields)
    angles = {name: wrap_deg(np.rad2deg(colvar.data[:, field_index[name]])) for name in names}

    rbias_fields = [field for field in colvar.fields if field.endswith(".rbias")]
    weights = None
    if rbias_fields:
        beta = 1.0 / (0.00831446261815324 * args.temperature)
        logw = beta * np.sum([colvar.data[:, field_index[field]] for field in rbias_fields], axis=0)
        weights = normalized_weights(logw)

    blocks = make_block_indices(time_ps, args.block_ps)
    samples = bootstrap_indices(blocks, len(time_ps), args.bootstrap, np.random.default_rng(args.seed))
    bins = np.linspace(-180.0, 180.0, args.bins + 1)
    summary_rows: list[dict[str, float | int | str]] = []
    hist_rows: list[dict[str, float | str]] = []

    for name in names:
        sampled_summary, sampled_hist = summarize_one(name, angles[name], time_ps, None, samples, bins)
        summary_rows.append(sampled_summary)
        hist_rows.extend(sampled_hist)
        if weights is not None:
            reweighted_summary, reweighted_hist = summarize_one(name, angles[name], time_ps, weights, samples, bins)
            summary_rows.append(reweighted_summary)
            hist_rows.extend(reweighted_hist)

    write_csv(args.outdir / "colvar_dihedral_summary.csv", summary_rows)
    write_csv(args.outdir / "colvar_dihedral_histograms.csv", hist_rows)
    plot_distributions(hist_rows, names, args.outdir / "colvar_sampled_distributions.png", args.title, "sampled")
    if weights is not None:
        plot_distributions(hist_rows, names, args.outdir / "colvar_reweighted_distributions.png", args.title, "reweighted")
        plot_fes_from_hist(hist_rows, names, args.outdir, args.temperature)
        np.savetxt(args.outdir / "colvar_logweights.dat", np.column_stack([time_ps, np.log(weights)]), header="time_ps log_normalized_weight")
    plot_timeseries(angles, time_ps, args.outdir / "colvar_dihedral_timeseries.png", f"{args.title} time series")

    print(f"Wrote {args.outdir / 'colvar_dihedral_summary.csv'}")
    print(f"Wrote {args.outdir / 'colvar_dihedral_histograms.csv'}")


if __name__ == "__main__":
    main()
