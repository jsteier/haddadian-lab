#!/usr/bin/env python3
"""
Plot an unweighted, occupancy-derived 2D free-energy landscape with unsupported
bins masked white.

This is a diagnostic step. It answers:
    Is the RMSD trajectory itself densely sampled before GaMD reweighting?

Example:
    python plot_raw_fel_diagnostic.py \
        --input ../systems/06_1/coordinates/06_1_CDR2_alpha_vs_peptide_RMSD.dat \
        --xmin 0 --xmax 11.5 \
        --ymin 0 --ymax 5 \
        --bin-x 0.30 --bin-y 0.30 \
        --cutoff 5 \
        --temperature 300 \
        --output ../systems/06_1/qc/06_1_CDR2_alpha_raw_FES.png
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--xmin", required=True, type=float)
    parser.add_argument("--xmax", required=True, type=float)
    parser.add_argument("--ymin", required=True, type=float)
    parser.add_argument("--ymax", required=True, type=float)
    parser.add_argument("--bin-x", required=True, type=float)
    parser.add_argument("--bin-y", required=True, type=float)
    parser.add_argument("--cutoff", default=5, type=int)
    parser.add_argument("--temperature", default=300.0, type=float)
    parser.add_argument("--emax", default=10.0, type=float)
    parser.add_argument("--title", default="Raw occupancy-derived FEL")
    parser.add_argument("--x-label", default="CDR backbone RMSD (Å)")
    parser.add_argument("--y-label", default="Peptide backbone RMSD (Å)")
    parser.add_argument("--output", required=True, type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    data = np.loadtxt(args.input, comments="#", usecols=(0, 1))
    data = np.atleast_2d(data)

    if data.shape[1] != 2:
        raise ValueError("Input must contain two numeric columns.")

    if not np.isfinite(data).all():
        raise ValueError("Input contains NaN or infinity.")

    x_edges = np.arange(args.xmin, args.xmax + args.bin_x, args.bin_x)
    y_edges = np.arange(args.ymin, args.ymax + args.bin_y, args.bin_y)

    counts, _, _ = np.histogram2d(
        data[:, 0],
        data[:, 1],
        bins=(x_edges, y_edges),
    )

    valid = counts >= args.cutoff
    if not np.any(valid):
        raise ValueError(
            "No bins meet the cutoff. Increase bin size or lower the cutoff."
        )

    k_b = 0.001987  # kcal mol^-1 K^-1
    free_energy = np.full(counts.shape, np.nan, dtype=float)
    free_energy[valid] = -k_b * args.temperature * np.log(counts[valid])
    free_energy[valid] -= np.nanmin(free_energy)
    free_energy[valid] = np.clip(free_energy[valid], 0, args.emax)

    retained_frames = int(counts[valid].sum())
    retained_fraction = retained_frames / len(data)

    occupied_bins = int(np.count_nonzero(counts))
    retained_bins = int(np.count_nonzero(valid))

    x_centers = 0.5 * (x_edges[:-1] + x_edges[1:])
    y_centers = 0.5 * (y_edges[:-1] + y_edges[1:])

    masked = np.ma.masked_invalid(free_energy.T)

    cmap = plt.get_cmap("turbo").copy()
    cmap.set_bad("white")

    levels = np.arange(0, args.emax + 0.5, 0.5)

    args.output.parent.mkdir(parents=True, exist_ok=True)

    figure, axis = plt.subplots(figsize=(9.5, 7.5))
    contour = axis.contourf(
        x_centers,
        y_centers,
        masked,
        levels=levels,
        cmap=cmap,
        vmin=0,
        vmax=args.emax,
        extend="max",
    )

    colorbar = figure.colorbar(contour, ax=axis)
    colorbar.set_label("Relative free energy (kcal/mol)")

    axis.set_xlim(args.xmin, args.xmax)
    axis.set_ylim(args.ymin, args.ymax)
    axis.set_xlabel(args.x_label)
    axis.set_ylabel(args.y_label)
    axis.set_title(args.title)

    figure.tight_layout()
    figure.savefig(args.output, dpi=300)
    plt.close(figure)

    print(f"Frames: {len(data)}")
    print(
        f"Observed x range: {data[:, 0].min():.4f} to "
        f"{data[:, 0].max():.4f} Å"
    )
    print(
        f"Observed y range: {data[:, 1].min():.4f} to "
        f"{data[:, 1].max():.4f} Å"
    )
    print(f"Occupied bins: {occupied_bins}")
    print(f"Bins meeting cutoff >= {args.cutoff}: {retained_bins}")
    print(
        f"Frames represented by retained bins: "
        f"{retained_frames}/{len(data)} ({retained_fraction:.1%})"
    )
    print(f"Saved: {args.output}")


if __name__ == "__main__":
    main()
