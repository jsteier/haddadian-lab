#!/usr/bin/env python3
"""Create a three-panel CDR FEL figure from existing CE2 XVG files.

The script changes only presentation:
- square histogram cells, matching the reference style
- white unsupported bins
- one panel each for CDR1, CDR2, and CDR3
- a fixed shared free-energy scale for valid cross-TCR comparison

It does not smooth, interpolate, or alter the CE2 values.

Example:
    python plot_fel_triptych_like_sample.py \
        --fel-root .. \
        --tcr 06 \
        --trial 1 \
        --chain alpha \
        --xmax 7 \
        --ymax 5 \
        --vmax 40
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
    parser.add_argument("--fel-root", required=True, type=Path)
    parser.add_argument("--tcr", required=True)
    parser.add_argument("--trial", required=True)
    parser.add_argument("--chain", required=True, choices=("alpha", "beta"))
    parser.add_argument("--xmin", type=float, default=0.0)
    parser.add_argument("--xmax", type=float, default=None)
    parser.add_argument("--ymin", type=float, default=0.0)
    parser.add_argument("--ymax", type=float, default=None)
    parser.add_argument("--vmin", type=float, default=0.0)
    parser.add_argument("--vmax", type=float, default=40.0)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument(
        "--title-trial",
        default=None,
        help="Optional trial text shown in titles, e.g. 3 instead of 1.",
    )
    return parser.parse_args()


def load_xvg(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rows: list[tuple[float, float, float]] = []

    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped or stripped.startswith(("#", "@")):
                continue

            fields = stripped.split()
            if len(fields) < 3:
                continue

            x_value = float(fields[0])
            y_value = float(fields[1])
            try:
                energy = float(fields[2])
            except ValueError:
                energy = np.nan

            rows.append((x_value, y_value, energy))

    if not rows:
        raise ValueError(f"No numeric PMF rows found in {path}")

    array = np.asarray(rows, dtype=float)
    x_values = np.unique(array[:, 0])
    y_values = np.unique(array[:, 1])

    x_lookup = {value: index for index, value in enumerate(x_values)}
    y_lookup = {value: index for index, value in enumerate(y_values)}

    grid = np.full((len(y_values), len(x_values)), np.nan, dtype=float)

    for x_value, y_value, energy in array:
        grid[y_lookup[y_value], x_lookup[x_value]] = energy

    return x_values, y_values, grid


def centers_to_edges(centers: np.ndarray) -> np.ndarray:
    if len(centers) < 2:
        width = 1.0
        return np.array([centers[0] - width / 2, centers[0] + width / 2])

    midpoints = 0.5 * (centers[:-1] + centers[1:])
    first = centers[0] - 0.5 * (centers[1] - centers[0])
    last = centers[-1] + 0.5 * (centers[-1] - centers[-2])
    return np.concatenate(([first], midpoints, [last]))


def main() -> None:
    args = parse_args()
    fel_root = args.fel_root.expanduser().resolve()
    system_name = f"{args.tcr}_{args.trial}"

    coordinate_names = [
        f"CDR1_{args.chain}",
        f"CDR2_{args.chain}",
        f"CDR3_{args.chain}",
    ]

    loaded: list[tuple[str, np.ndarray, np.ndarray, np.ndarray]] = []

    for coordinate_name in coordinate_names:
        xvg_path = (
            fel_root
            / "systems"
            / system_name
            / "results"
            / coordinate_name
            / f"{system_name}_{coordinate_name}_vs_peptide_FES_CE2.xvg"
        )

        if not xvg_path.is_file():
            raise FileNotFoundError(f"Missing XVG file: {xvg_path}")

        x_values, y_values, grid = load_xvg(xvg_path)
        loaded.append((coordinate_name, x_values, y_values, grid))

    if args.xmax is None:
        args.xmax = max(float(np.max(item[1])) for item in loaded)
    if args.ymax is None:
        args.ymax = max(float(np.max(item[2])) for item in loaded)

    cmap = plt.get_cmap("turbo").copy()
    cmap.set_bad("white")

    figure, axes = plt.subplots(1, 3, figsize=(18, 5.6), constrained_layout=True)

    shown_trial = args.title_trial if args.title_trial is not None else args.trial

    for loop_number, (axis, loaded_item) in enumerate(zip(axes, loaded), start=1):
        coordinate_name, x_values, y_values, grid = loaded_item
        masked_grid = np.ma.masked_invalid(grid)

        x_edges = centers_to_edges(x_values)
        y_edges = centers_to_edges(y_values)

        image = axis.pcolormesh(
            x_edges,
            y_edges,
            masked_grid,
            cmap=cmap,
            vmin=args.vmin,
            vmax=args.vmax,
            shading="flat",
            antialiased=False,
        )

        axis.set_xlim(args.xmin, args.xmax)
        axis.set_ylim(args.ymin, args.ymax)
        axis.set_xlabel("CDR RMSD (Å)")
        axis.set_ylabel("Peptide RMSD (Å)")
        axis.set_title(
            f"{args.tcr}_{shown_trial} {args.chain} Chain CDR {loop_number}"
        )
        axis.tick_params(labelsize=10)

        colorbar = figure.colorbar(image, ax=axis, fraction=0.046, pad=0.025)
        colorbar.set_label("Relative free energy (kcal/mol)")
        colorbar.set_ticks(np.linspace(args.vmin, args.vmax, 5))

    if args.output is None:
        args.output = (
            fel_root
            / "combined_results"
            / f"{system_name}_{args.chain}_CDR1_to_CDR3_FES_triptych.png"
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.output, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(figure)

    print(f"Saved: {args.output}")
    print(f"Shared x range: {args.xmin} to {args.xmax} Å")
    print(f"Shared y range: {args.ymin} to {args.ymax} Å")
    print(f"Shared free-energy range: {args.vmin} to {args.vmax} kcal/mol")


if __name__ == "__main__":
    main()
