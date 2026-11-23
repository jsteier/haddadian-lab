#!/usr/bin/env python3
"""
plot_FEL_detailed.py

Standalone visualization script for an EXISTING 2D PyReweighting FEL.

This script does NOT:
- modify PyReweighting
- modify the PMF/XVG file
- recalculate GaMD weights
- change the X/Y axis range
- change the requested energy scale

It only makes a second, presentation-style PNG from:
1. an existing PMF .xvg file, and
2. the original 2-column RMSD-vs-COM coordinate file.

Why the coordinate file is used:
The coordinate file lets this script reconstruct which PMF bins were actually
sampled. That means true background can stay white while sampled high-energy
edge bins are retained instead of being cropped away.

Visual treatment:
- masked Gaussian smoothing inside/near the sampled basin
- high-resolution interpolation for more internal detail
- slight display-only softening of basin borders
- fixed 0..Emax color scale
- fixed user-specified X/Y limits

Example:
python plot_FEL_detailed.py \
    --pmf pmf-c2-16_2_Interface_RMSD_vs_TCR_MHC_Interface_COM.dat.xvg \
    --coords 16_2_Interface_RMSD_vs_TCR_MHC_Interface_COM.dat \
    --output 16_2_Interface_RMSD_vs_COM_detailed.png \
    --xmin 0 --xmax 7 \
    --ymin 11.8 --ymax 17.4 \
    --emax 40 \
    --cutoff 10
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import numpy as np
from scipy.ndimage import gaussian_filter, zoom


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Make a smoother, more detailed visualization from an existing "
            "2D PyReweighting PMF without modifying the underlying FEL."
        )
    )

    parser.add_argument(
        "--pmf",
        required=True,
        help="Existing 3-column PMF/XVG file: X Y free_energy.",
    )
    parser.add_argument(
        "--coords",
        required=True,
        help="Original 2-column RMSD-vs-COM coordinate file.",
    )
    parser.add_argument(
        "--output",
        default="2D_Free_energy_surface_detailed.png",
        help="Output PNG filename.",
    )

    parser.add_argument("--xmin", type=float, required=True)
    parser.add_argument("--xmax", type=float, required=True)
    parser.add_argument("--ymin", type=float, required=True)
    parser.add_argument("--ymax", type=float, required=True)

    parser.add_argument(
        "--emax",
        type=float,
        default=40.0,
        help="Maximum displayed free energy. Keep identical across TCRs.",
    )
    parser.add_argument(
        "--cutoff",
        type=int,
        default=10,
        help=(
            "Raw occupancy cutoff used to define sufficiently sampled bins. "
            "Use the same value as the PyReweighting run."
        ),
    )

    parser.add_argument(
        "--sigma",
        type=float,
        default=0.65,
        help=(
            "Display-only Gaussian smoothing in original grid-bin units. "
            "0.5-0.8 is conservative. Default: 0.65."
        ),
    )
    parser.add_argument(
        "--upsample",
        type=int,
        default=6,
        help=(
            "Display-only grid upsampling factor. "
            "Higher values make the rendered basin smoother. Default: 6."
        ),
    )
    parser.add_argument(
        "--edge-support",
        type=float,
        default=0.22,
        help=(
            "Controls how much of the smoothed sampled border remains visible. "
            "Lower values show slightly more edge; higher values crop more. "
            "Recommended 0.15-0.35. Default: 0.22."
        ),
    )

    parser.add_argument(
        "--title",
        default="Interface RMSD vs TCR-MHC Interface COM Distance",
    )
    parser.add_argument(
        "--xlab",
        default="Interface backbone RMSD (A)",
    )
    parser.add_argument(
        "--ylab",
        default="TCR-MHC interface COM distance (A)",
    )

    parser.add_argument(
        "--contours",
        action="store_true",
        help="Add subtle free-energy contour lines.",
    )
    parser.add_argument(
        "--contour-step",
        type=float,
        default=5.0,
        help="Contour spacing in kcal/mol if --contours is used.",
    )

    return parser.parse_args()


def load_pmf(filename):
    rows = []

    with open(filename, "r", encoding="utf-8") as handle:
        for line in handle:
            stripped = line.strip()

            if not stripped:
                continue

            if stripped.startswith("#") or stripped.startswith("@"):
                continue

            parts = stripped.split()

            if len(parts) < 3:
                continue

            try:
                x = float(parts[0])
                y = float(parts[1])
                energy = float(parts[2])
            except ValueError:
                continue

            rows.append((x, y, energy))

    if not rows:
        raise ValueError(
            f"No usable X/Y/PMF rows were found in: {filename}"
        )

    rows = np.asarray(rows, dtype=float)

    x_values = np.unique(rows[:, 0])
    y_values = np.unique(rows[:, 1])

    x_values.sort()
    y_values.sort()

    grid = np.full(
        (len(x_values), len(y_values)),
        np.nan,
        dtype=float,
    )

    x_index = {value: i for i, value in enumerate(x_values)}
    y_index = {value: i for i, value in enumerate(y_values)}

    for x, y, energy in rows:
        grid[x_index[x], y_index[y]] = energy

    return x_values, y_values, grid


def infer_edges(values):
    if len(values) < 2:
        raise ValueError(
            "At least two grid coordinates are required to infer bin edges."
        )

    diffs = np.diff(values)
    positive_diffs = diffs[diffs > 0]

    if len(positive_diffs) == 0:
        raise ValueError("Could not infer a positive grid spacing.")

    step = float(np.median(positive_diffs))
    edges = np.concatenate([values, [values[-1] + step]])

    return edges, step


def load_coordinates(filename):
    data = np.loadtxt(
        filename,
        usecols=(0, 1),
        dtype=float,
    )
    data = np.atleast_2d(data)

    if data.shape[1] != 2:
        raise ValueError(
            f"Coordinate file must have two numeric columns; got {data.shape}."
        )

    if not np.all(np.isfinite(data)):
        raise ValueError(
            "Coordinate file contains NaN or infinite values."
        )

    return data


def reconstruct_sampling(coords, x_edges, y_edges):
    counts, _, _ = np.histogram2d(
        coords[:, 0],
        coords[:, 1],
        bins=(x_edges, y_edges),
    )

    return counts


def prepare_visual_surface(
    pmf,
    counts,
    cutoff,
    emax,
    sigma,
    upsample,
    edge_support,
):
    if cutoff < 1:
        raise ValueError("--cutoff must be at least 1.")

    if sigma < 0:
        raise ValueError("--sigma cannot be negative.")

    if upsample < 1:
        raise ValueError("--upsample must be >= 1.")

    if not (0.0 < edge_support <= 1.0):
        raise ValueError("--edge-support must be between 0 and 1.")

    sampled = counts >= cutoff

    if not np.any(sampled):
        raise ValueError(
            "No bins meet the requested occupancy cutoff."
        )

    work = np.asarray(pmf, dtype=float).copy()

    # If a sampled bin is NaN because a previous plotting script masked
    # Emax-saturated values, restore it to Emax for display only.
    work[sampled & ~np.isfinite(work)] = emax

    finite = np.isfinite(work)
    work[finite] = np.clip(work[finite], 0.0, emax)

    source_valid = sampled & np.isfinite(work)

    values = np.where(source_valid, work, 0.0)
    weights = source_valid.astype(float)

    if sigma > 0:
        smooth_num = gaussian_filter(
            values,
            sigma=sigma,
            mode="nearest",
        )
        smooth_den = gaussian_filter(
            weights,
            sigma=sigma,
            mode="nearest",
        )
    else:
        smooth_num = values
        smooth_den = weights

    smoothed = np.full_like(
        smooth_num,
        np.nan,
        dtype=float,
    )

    usable = smooth_den > 1.0e-12
    smoothed[usable] = smooth_num[usable] / smooth_den[usable]

    high_surface = zoom(
        smoothed,
        zoom=upsample,
        order=3,
        mode="nearest",
        prefilter=True,
    )

    high_support = zoom(
        smooth_den,
        zoom=upsample,
        order=1,
        mode="nearest",
        prefilter=False,
    )

    high_mask = (
        (high_support < edge_support)
        | ~np.isfinite(high_surface)
    )

    high_surface = np.clip(
        high_surface,
        0.0,
        emax,
    )

    high_surface = np.ma.array(
        high_surface,
        mask=high_mask,
    )

    return high_surface, sampled


def plot_surface(surface, args):
    cmap = plt.cm.jet.copy()
    cmap.set_bad("white")

    fig, ax = plt.subplots(
        figsize=(10.8, 8.5)
    )

    image = ax.imshow(
        surface.T,
        extent=[
            args.xmin,
            args.xmax,
            args.ymin,
            args.ymax,
        ],
        origin="lower",
        aspect="auto",
        interpolation="bilinear",
        cmap=cmap,
        vmin=0.0,
        vmax=args.emax,
    )

    if args.contours:
        levels = np.arange(
            args.contour_step,
            args.emax,
            args.contour_step,
        )

        nx = surface.shape[0]
        ny = surface.shape[1]

        x_grid = np.linspace(
            args.xmin,
            args.xmax,
            nx,
        )
        y_grid = np.linspace(
            args.ymin,
            args.ymax,
            ny,
        )

        ax.contour(
            x_grid,
            y_grid,
            surface.T,
            levels=levels,
            linewidths=0.45,
            colors="black",
            alpha=0.30,
        )

    cbar = fig.colorbar(
        image,
        ax=ax,
        ticks=np.linspace(0.0, args.emax, 5),
        fraction=0.046,
        pad=0.04,
    )

    cbar.set_label(
        "Relative free energy (kcal/mol)",
        fontsize=17,
    )
    cbar.ax.tick_params(
        labelsize=14
    )

    ax.set_xlim(
        args.xmin,
        args.xmax,
    )
    ax.set_ylim(
        args.ymin,
        args.ymax,
    )

    ax.set_xlabel(
        args.xlab,
        fontsize=18,
    )
    ax.set_ylabel(
        args.ylab,
        fontsize=18,
    )
    ax.set_title(
        args.title,
        fontsize=22,
    )

    ax.tick_params(
        axis="both",
        labelsize=14,
    )

    fig.tight_layout()

    fig.savefig(
        args.output,
        dpi=350,
        bbox_inches="tight",
        facecolor="white",
    )

    plt.close(fig)


def main():
    args = parse_args()

    if args.xmax <= args.xmin:
        raise ValueError("--xmax must be greater than --xmin.")

    if args.ymax <= args.ymin:
        raise ValueError("--ymax must be greater than --ymin.")

    if args.emax <= 0:
        raise ValueError("--emax must be > 0.")

    x_values, y_values, pmf = load_pmf(
        args.pmf
    )

    x_edges, dx = infer_edges(
        x_values
    )
    y_edges, dy = infer_edges(
        y_values
    )

    coords = load_coordinates(
        args.coords
    )

    counts = reconstruct_sampling(
        coords=coords,
        x_edges=x_edges,
        y_edges=y_edges,
    )

    if counts.shape != pmf.shape:
        raise ValueError(
            "PMF grid shape and reconstructed occupancy grid do not match:\n"
            f"  PMF shape:    {pmf.shape}\n"
            f"  count shape:  {counts.shape}"
        )

    surface, sampled = prepare_visual_surface(
        pmf=pmf,
        counts=counts,
        cutoff=args.cutoff,
        emax=args.emax,
        sigma=args.sigma,
        upsample=args.upsample,
        edge_support=args.edge_support,
    )

    print("------------------------------------------------------------")
    print("Detailed FEL plotting only")
    print("------------------------------------------------------------")
    print(f"PMF file:                  {args.pmf}")
    print(f"Coordinate file:           {args.coords}")
    print(f"Original PMF grid:         {pmf.shape[0]} x {pmf.shape[1]}")
    print(f"Original X spacing:        {dx:.6f}")
    print(f"Original Y spacing:        {dy:.6f}")
    print(f"Raw coordinate frames:     {len(coords)}")
    print(f"Sampled bins >= cutoff:    {int(np.sum(sampled))}")
    print(f"Display smoothing sigma:   {args.sigma}")
    print(f"Display upsample factor:   {args.upsample}")
    print(f"Border support threshold:  {args.edge_support}")
    print(f"Fixed energy scale:        0 to {args.emax} kcal/mol")
    print(
        "Fixed plot axes:          "
        f"X {args.xmin}..{args.xmax}, "
        f"Y {args.ymin}..{args.ymax}"
    )
    print("------------------------------------------------------------")

    plot_surface(
        surface=surface,
        args=args,
    )

    print(f"Saved: {args.output}")
    print("")
    print(
        "No PyReweighting script or PMF file was modified."
    )


if __name__ == "__main__":
    main()
