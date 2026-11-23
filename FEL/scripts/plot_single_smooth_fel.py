#!/usr/bin/env python3
"""
Create one smooth, individual FEL figure from a PyReweighting CE2 XVG grid.

The script:
  - preserves unsupported bins as white;
  - applies mild mask-aware Gaussian smoothing only inside sampled bins;
  - produces one figure, not a combined multi-panel figure;
  - keeps the sampled-region boundary sharp and the colorbar rectangular;
  - keeps the requested common axes and free-energy scale.

The original XVG values remain unchanged.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser()

    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)

    parser.add_argument("--title", required=True)
    parser.add_argument("--xlabel", required=True)
    parser.add_argument("--ylabel", required=True)

    parser.add_argument("--xmin", required=True, type=float)
    parser.add_argument("--xmax", required=True, type=float)
    parser.add_argument("--ymin", required=True, type=float)
    parser.add_argument("--ymax", required=True, type=float)

    parser.add_argument("--vmin", default=0.0, type=float)
    parser.add_argument("--vmax", default=40.0, type=float)

    parser.add_argument(
        "--sigma",
        default=0.8,
        type=float,
        help=(
            "Gaussian smoothing in grid-cell units. "
            "Use 0 to disable smoothing."
        ),
    )

    parser.add_argument(
        "--levels",
        default=200,
        type=int,
        help="Number of filled-contour color levels.",
    )

    parser.add_argument(
        "--support-threshold",
        default=0.12,
        type=float,
        help=(
            "Minimum smoothed sampling support required to draw a value. "
            "Higher values keep the white boundary tighter."
        ),
    )

    return parser.parse_args()


def load_xvg_grid(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rows: list[tuple[float, float, float]] = []

    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()

            if not line or line.startswith(("#", "@")):
                continue

            fields = line.split()

            if len(fields) < 3:
                continue

            try:
                x_value = float(fields[0])
                y_value = float(fields[1])
                energy = float(fields[2])
            except ValueError:
                continue

            rows.append((x_value, y_value, energy))

    if not rows:
        raise ValueError(f"No numerical XYZ values were found in {path}")

    values = np.asarray(rows, dtype=float)

    x_values = np.unique(values[:, 0])
    y_values = np.unique(values[:, 1])

    x_lookup = {value: index for index, value in enumerate(x_values)}
    y_lookup = {value: index for index, value in enumerate(y_values)}

    grid = np.full(
        (len(y_values), len(x_values)),
        np.nan,
        dtype=float,
    )

    for x_value, y_value, energy in rows:
        grid[y_lookup[y_value], x_lookup[x_value]] = energy

    return x_values, y_values, grid


def smooth_masked_grid(
    grid: np.ndarray,
    sigma: float,
    support_threshold: float,
) -> np.ndarray:
    """
    Smooth energy values without expanding the sampled-region boundary.

    The Gaussian filter uses neighboring sampled bins to smooth the internal
    colors, but the final mask is reset to the original finite-bin mask. This
    keeps the outer silhouette sharp instead of rounding or spreading it into
    unsupported space.

    support_threshold is retained for command-line compatibility with the run
    script, but the sharp-boundary mode deliberately uses the original mask.
    """
    finite = np.isfinite(grid)

    if not np.any(finite):
        raise ValueError("The FEL grid contains no finite values.")

    if sigma <= 0:
        return grid.copy()

    numerical_grid = np.where(finite, grid, 0.0)
    numerical_mask = finite.astype(float)

    weighted_sum = gaussian_filter(
        numerical_grid * numerical_mask,
        sigma=sigma,
        mode="constant",
        cval=0.0,
    )

    support = gaussian_filter(
        numerical_mask,
        sigma=sigma,
        mode="constant",
        cval=0.0,
    )

    smoothed = np.full(grid.shape, np.nan, dtype=float)

    np.divide(
        weighted_sum,
        support,
        out=smoothed,
        where=support > 1e-12,
    )

    # Critical: restore the original sampled-bin mask after smoothing.
    # This keeps the outer boundary sharp and white outside sampled bins.
    smoothed[~finite] = np.nan

    return smoothed


def main() -> None:
    args = parse_arguments()

    if args.xmax <= args.xmin:
        raise ValueError("xmax must be greater than xmin.")

    if args.ymax <= args.ymin:
        raise ValueError("ymax must be greater than ymin.")

    if args.vmax <= args.vmin:
        raise ValueError("vmax must be greater than vmin.")

    if args.levels < 10:
        raise ValueError("levels must be at least 10.")

    x_values, y_values, energy_grid = load_xvg_grid(args.input)

    smooth_grid = smooth_masked_grid(
        energy_grid,
        sigma=args.sigma,
        support_threshold=args.support_threshold,
    )

    # Avoid drawing values outside the configured display range.
    smooth_grid = np.where(
        np.isfinite(smooth_grid),
        np.clip(smooth_grid, args.vmin, args.vmax),
        np.nan,
    )

    x_mesh, y_mesh = np.meshgrid(x_values, y_values)
    masked_energy = np.ma.masked_invalid(smooth_grid)

    colormap = plt.get_cmap("jet").copy()
    colormap.set_bad("white")

    contour_levels = np.linspace(
        args.vmin,
        args.vmax,
        args.levels,
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)

    figure, axis = plt.subplots(
        figsize=(8.2, 6.7),
        dpi=300,
        constrained_layout=True,
    )

    contour = axis.contourf(
        x_mesh,
        y_mesh,
        masked_energy,
        levels=contour_levels,
        cmap=colormap,
        vmin=args.vmin,
        vmax=args.vmax,
        extend="neither",
        antialiased=False,
        corner_mask=False,
    )

    colorbar_ticks = np.linspace(
        args.vmin,
        args.vmax,
        5,
    )

    colorbar = figure.colorbar(
        contour,
        ax=axis,
        ticks=colorbar_ticks,
        fraction=0.046,
        pad=0.035,
        extend="neither",
    )

    colorbar.set_label(
        "Relative free energy (kcal/mol)",
        fontsize=16,
    )
    colorbar.ax.tick_params(labelsize=13)

    axis.set_xlim(args.xmin, args.xmax)
    axis.set_ylim(args.ymin, args.ymax)

    axis.set_xlabel(args.xlabel, fontsize=17)
    axis.set_ylabel(args.ylabel, fontsize=17)
    axis.set_title(args.title, fontsize=20)

    axis.tick_params(axis="both", labelsize=13)
    axis.set_facecolor("white")

    figure.savefig(
        args.output,
        bbox_inches="tight",
        facecolor="white",
    )

    plt.close(figure)

    finite_count = int(np.isfinite(energy_grid).sum())
    plotted_count = int(np.isfinite(smooth_grid).sum())

    print(f"Smooth FEL saved: {args.output}")
    print(f"Finite source bins: {finite_count}")
    print(f"Displayed smooth bins: {plotted_count}")
    print(f"Display smoothing sigma: {args.sigma}")


if __name__ == "__main__":
    main()
