#!/usr/bin/env python3
"""Analyze anion AMOEBA basin-sampling replicas and combine distributions."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ANGLE_FIELDS = ["tau", "alpha_oh", "alpha_oh_prime", "gamma", "gamma_prime"]
WINDOWS = {
    "tau_plus60": ("tau", lambda values: (values >= 30.0) & (values <= 90.0)),
    "tau_trans": ("tau", lambda values: np.abs(values) >= 150.0),
    "gamma_plus24": ("gamma", lambda values: (values >= -30.0) & (values <= 90.0)),
    "gamma_m140": ("gamma", lambda values: values <= -110.0),
    "gamma_near0": ("gamma", lambda values: np.abs(values) <= 30.0),
    "gamma_prime_plus24": ("gamma_prime", lambda values: (values >= -30.0) & (values <= 90.0)),
    "gamma_prime_m140": ("gamma_prime", lambda values: values <= -110.0),
    "gamma_prime_near0": ("gamma_prime", lambda values: np.abs(values) <= 30.0),
    "alpha_oh_gplus": ("alpha_oh", lambda values: (values >= 0.0) & (values <= 120.0)),
    "alpha_oh_prime_gplus": ("alpha_oh_prime", lambda values: (values >= 0.0) & (values <= 120.0)),
}


def wrap_deg(values: np.ndarray | float) -> np.ndarray | float:
    return (np.asarray(values) + 180.0) % 360.0 - 180.0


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
        raise ValueError(f"No COLVAR rows in {path}")
    return fields, np.asarray(rows, dtype=float)


def sector_mask(values: np.ndarray, sector: str) -> np.ndarray:
    if sector == "p60":
        return (values >= 30.0) & (values <= 90.0)
    if sector == "p24":
        return (values >= -30.0) & (values <= 90.0)
    if sector == "m140":
        return values <= -110.0
    raise ValueError(sector)


def basin_mask(angles: dict[str, np.ndarray], sectors: dict[str, str]) -> np.ndarray:
    mask = np.ones(len(next(iter(angles.values()))), dtype=bool)
    for name, sector in sectors.items():
        mask &= sector_mask(angles[name], sector)
    return mask


def normalized_metad_weights(fields: list[str], data: np.ndarray) -> np.ndarray:
    field_index = {name: index for index, name in enumerate(fields)}
    rbias = [name for name in fields if name.endswith(".rbias")]
    if not rbias:
        return np.ones(data.shape[0]) / data.shape[0]
    beta = 1.0 / (0.00831446261815324 * 300.0)
    logw = beta * np.sum([data[:, field_index[name]] for name in rbias], axis=0)
    weights = np.exp(logw - np.max(logw))
    return weights / np.sum(weights)


def hist(values: np.ndarray, bins: np.ndarray) -> np.ndarray:
    counts, _ = np.histogram(values, bins=bins)
    total = np.sum(counts)
    width = bins[1] - bins[0]
    if total <= 0:
        return np.zeros(len(bins) - 1)
    return counts / total / width


def weighted_hist(values: np.ndarray, weights: np.ndarray, bins: np.ndarray) -> np.ndarray:
    counts, _ = np.histogram(values, bins=bins, weights=weights)
    total = np.sum(counts)
    width = bins[1] - bins[0]
    if total <= 0:
        return np.zeros(len(bins) - 1)
    return counts / total / width


def write_csv(path: Path, rows: list[dict[str, float | int | str]]) -> None:
    if not rows:
        return
    fields: list[str] = []
    for row in rows:
        for field in row:
            if field not in fields:
                fields.append(field)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--skip-ps", type=float, default=1000.0)
    parser.add_argument("--bins", type=int, default=144)
    args = parser.parse_args()

    campaign = args.campaign.resolve()
    out = args.out or (campaign / "analysis/combined")
    out.mkdir(parents=True, exist_ok=True)
    config = json.loads((campaign / "config/basins.json").read_text())
    bins = np.linspace(-180.0, 180.0, args.bins + 1)
    centers = 0.5 * (bins[:-1] + bins[1:])

    wt_fields, wt_data = read_colvar(Path(config["colvar"]))
    wt_index = {name: index for index, name in enumerate(wt_fields)}
    wt_weights = normalized_metad_weights(wt_fields, wt_data)
    wt_angles = {name: wrap_deg(np.rad2deg(wt_data[:, wt_index[name]])) for name in ANGLE_FIELDS}

    basin_by_name = {basin["name"]: basin for basin in config["basins"]}
    selected_names = list(basin_by_name)
    selected_masks = {name: basin_mask(wt_angles, basin_by_name[name]["sectors"]) for name in selected_names}
    selected_weight = sum(float(np.sum(wt_weights[selected_masks[name]])) for name in selected_names)
    residual_mask = np.ones(len(wt_weights), dtype=bool)
    for mask in selected_masks.values():
        residual_mask &= ~mask
    residual_weight = float(np.sum(wt_weights[residual_mask]))

    quality_rows: list[dict[str, float | int | str]] = []
    conditional_hists: dict[str, dict[str, np.ndarray]] = {}
    for basin_name in selected_names:
        basin = basin_by_name[basin_name]
        per_dihedral_values = {name: [] for name in ANGLE_FIELDS}
        for replica in range(1, int(config["replicas_per_basin"]) + 1):
            path = campaign / "replicas" / basin_name / f"rep{replica}" / "COLVAR"
            if not path.exists():
                quality_rows.append({"basin": basin_name, "replica": replica, "status": "missing", "n_frames": 0})
                continue
            fields, data = read_colvar(path)
            index = {name: field_index for field_index, name in enumerate(fields)}
            time = data[:, index["time"]]
            keep_time = time >= (time[0] + args.skip_ps)
            angles = {name: wrap_deg(np.rad2deg(data[:, index[name]])) for name in ANGLE_FIELDS}
            keep_basin = basin_mask(angles, basin["sectors"])
            keep = keep_time & keep_basin
            quality_rows.append(
                {
                    "basin": basin_name,
                    "replica": replica,
                    "status": "ok",
                    "n_frames": int(len(time)),
                    "n_after_skip": int(np.sum(keep_time)),
                    "n_in_basin_after_skip": int(np.sum(keep)),
                    "basin_retention_fraction": float(np.sum(keep) / max(1, np.sum(keep_time))),
                }
            )
            for name in ANGLE_FIELDS:
                per_dihedral_values[name].append(angles[name][keep])
        conditional_hists[basin_name] = {}
        for name in ANGLE_FIELDS:
            values = np.concatenate(per_dihedral_values[name]) if per_dihedral_values[name] else np.asarray([])
            conditional_hists[basin_name][name] = hist(values, bins)

    residual_hists = {
        name: weighted_hist(wt_angles[name][residual_mask], wt_weights[residual_mask], bins)
        for name in ANGLE_FIELDS
    }
    combined_hists: dict[str, np.ndarray] = {}
    covered_hists: dict[str, np.ndarray] = {}
    for name in ANGLE_FIELDS:
        combined = residual_weight * residual_hists[name]
        covered = np.zeros(args.bins)
        for basin_name in selected_names:
            weight = float(np.sum(wt_weights[selected_masks[basin_name]]))
            combined += weight * conditional_hists[basin_name][name]
            covered += (weight / selected_weight) * conditional_hists[basin_name][name]
        combined_hists[name] = combined
        covered_hists[name] = covered

    hist_rows: list[dict[str, float | str]] = []
    for name in ANGLE_FIELDS:
        for angle, density in zip(centers, combined_hists[name]):
            hist_rows.append({"distribution": "coverage_adjusted", "dihedral": name, "angle_deg": float(angle), "density_per_deg": float(density)})
        for angle, density in zip(centers, covered_hists[name]):
            hist_rows.append({"distribution": "selected_basins_renormalized", "dihedral": name, "angle_deg": float(angle), "density_per_deg": float(density)})
    write_csv(out / "combined_dihedral_histograms.csv", hist_rows)

    metric_rows: list[dict[str, float | str]] = []
    for distribution, hists in [("coverage_adjusted", combined_hists), ("selected_basins_renormalized", covered_hists)]:
        for metric, (dihedral, mask_fn) in WINDOWS.items():
            mask = mask_fn(centers)
            width = bins[1] - bins[0]
            metric_rows.append(
                {
                    "distribution": distribution,
                    "metric": metric,
                    "population": float(np.sum(hists[dihedral][mask]) * width),
                }
            )
    write_csv(out / "pdf_window_metrics.csv", metric_rows)
    write_csv(out / "replica_quality.csv", quality_rows)

    ncols = 2
    nrows = int(np.ceil(len(ANGLE_FIELDS) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(11, 3.3 * nrows), sharex=True)
    axes = np.asarray(axes).ravel()
    for ax, name in zip(axes, ANGLE_FIELDS):
        ax.plot(centers, combined_hists[name], color="#dc2626", lw=2.0, label="coverage adjusted")
        ax.plot(centers, covered_hists[name], color="#2563eb", lw=1.5, label="selected basins")
        ax.set_title(name)
        ax.set_xlim(-180, 180)
        ax.set_xticks(np.arange(-180, 181, 60))
        ax.set_ylabel("density / deg")
        ax.grid(True, color="#d1d5db", lw=0.6, alpha=0.75)
    for ax in axes[len(ANGLE_FIELDS) :]:
        ax.axis("off")
    axes[0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out / "combined_dihedral_distributions.png", dpi=220)
    plt.close(fig)

    readme = [
        "# Anion AMOEBA Basin-Sampling Distribution Analysis",
        "",
        f"Selected basin WTMetaD coverage: {selected_weight:.3f}",
        f"Residual WTMetaD coverage retained from WTMetaD reweighting: {residual_weight:.3f}",
        "",
        "Outputs:",
        "",
        "- `replica_quality.csv`: retention and missing-output checks.",
        "- `combined_dihedral_histograms.csv`: conditional-distribution histograms.",
        "- `pdf_window_metrics.csv`: PDF-relevant window populations.",
        "- `combined_dihedral_distributions.png`: distribution overlay.",
    ]
    (out / "README.md").write_text("\n".join(readme) + "\n")


if __name__ == "__main__":
    main()
