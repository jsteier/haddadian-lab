#!/usr/bin/env python3

"""
PyReweighting-2D-RMSD-fixed-v2.py

Clean 2D GaMD free-energy reweighting script for interface RMSD vs COM.

Modified from PyReweighting by the Miao Lab:
    https://github.com/MiaoLab20/pyreweighting
Copyright 2014-2019 Yinglong Miao and William Sinko. The upstream licence
permits modification subject to citing:

    Miao Y, Sinko W, Pierce L, Bucher D, Walker RC, McCammon JA (2014)
    Improved reweighting of accelerated molecular dynamics simulations for
    free energy calculation. J Chem Theory Comput 10(7): 2677-2689.

Main fixes:
1. Correct dV_mat construction for cumulant expansion.
2. Validate that coordinate and weight files contain the same number of frames.
3. Require exactly two reaction-coordinate columns from the coordinate file.
4. Mask low-population / saturated Emax bins when plotting.
5. Plot masked regions as white.
6. Write masked/background PMF bins as NaN for downstream plots.
7. Smooth the displayed FEL with bilinear interpolation.
8. Preserve the expected PyReweighting-style output filenames.

Typical use:
python PyReweighting-2D-RMSD-fixed.py \
    -input 16_2_Interface_RMSD_vs_TCR_MHC_Interface_COM.dat \
    -weight weights.dat \
    -job amdweight_CE \
    -discX 0.1 \
    -discY 0.1 \
    -cutoff 10 \
    -T 300 \
    -Emax 8 \
    -xlab "Interface RMSD (A)" \
    -ylab "TCR-MHC interface COM distance (A)" \
    -title "TCR 16 Trial 2"
"""

import argparse
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import numpy as np
from scipy import special


KB_KCAL = 0.001987


def parse_args():
    parser = argparse.ArgumentParser(
        description="2D GaMD free-energy reweighting for RMSD vs COM."
    )

    parser.add_argument(
        "-input",
        dest="input",
        required=True,
        help="Two-column coordinate file.",
    )
    parser.add_argument(
        "-job",
        dest="job",
        required=True,
        choices=["noweight", "amdweight", "amdweight_MC", "amdweight_CE"],
        help="Reweighting method.",
    )
    parser.add_argument(
        "-weight",
        dest="weight",
        default=None,
        help="GaMD weight file. Required for reweighted jobs.",
    )
    parser.add_argument(
        "-Xdim",
        dest="Xdim",
        nargs=2,
        type=float,
        default=None,
        metavar=("XMIN", "XMAX"),
        help="Optional X-axis range.",
    )
    parser.add_argument(
        "-Ydim",
        dest="Ydim",
        nargs=2,
        type=float,
        default=None,
        metavar=("YMIN", "YMAX"),
        help="Optional Y-axis range.",
    )
    parser.add_argument(
        "-discX",
        dest="discX",
        type=float,
        default=0.1,
        help="X-bin width.",
    )
    parser.add_argument(
        "-discY",
        dest="discY",
        type=float,
        default=0.1,
        help="Y-bin width.",
    )
    parser.add_argument(
        "-cutoff",
        dest="cutoff",
        type=int,
        default=10,
        help="Minimum raw frame count required for a plotted bin.",
    )
    parser.add_argument(
        "-T",
        dest="T",
        type=float,
        default=300.0,
        help="Temperature in Kelvin.",
    )
    parser.add_argument(
        "-Emax",
        dest="Emax",
        type=float,
        default=8.0,
        help="Maximum displayed relative free energy in kcal/mol.",
    )
    parser.add_argument(
        "-order",
        dest="order",
        type=int,
        default=10,
        help="Maclaurin expansion order for amdweight_MC.",
    )
    parser.add_argument(
        "-fit",
        dest="fit",
        default=None,
        help="Accepted for compatibility with older wrappers; not used here.",
    )
    parser.add_argument(
        "-title",
        dest="title",
        default="PMF",
        help="Plot title.",
    )
    parser.add_argument(
        "-xlab",
        dest="xlab",
        default="Interface RMSD (A)",
        help="X-axis label.",
    )
    parser.add_argument(
        "-ylab",
        dest="ylab",
        default="TCR-MHC interface COM distance (A)",
        help="Y-axis label.",
    )

    return parser.parse_args()


def load_coordinates(filename):
    data = np.loadtxt(filename, usecols=(0, 1), dtype=float)
    data = np.atleast_2d(data)

    if data.shape[1] != 2:
        raise ValueError(
            f"Coordinate file must contain two numeric columns; got shape {data.shape}."
        )

    if not np.all(np.isfinite(data)):
        raise ValueError("Coordinate file contains NaN or infinite values.")

    print(f"DATA LOADED:    {filename}")
    print(f"Coordinate rows: {len(data)}")

    return data


def load_weights(rows, args):
    reweighted_jobs = {"amdweight", "amdweight_MC", "amdweight_CE"}

    if args.job not in reweighted_jobs:
        return np.ones(rows, dtype=float), np.zeros(rows, dtype=float)

    if not args.weight:
        raise ValueError(f"-weight is required for job type {args.job}.")

    weight_data = np.loadtxt(args.weight, dtype=float)
    weight_data = np.atleast_2d(weight_data)

    if len(weight_data) != rows:
        raise ValueError(
            "Coordinate/weight row mismatch:\n"
            f"  coordinate rows = {rows}\n"
            f"  weight rows     = {len(weight_data)}\n"
            "The files must represent the same frames in the same order."
        )

    if weight_data.shape[1] < 3:
        raise ValueError(
            "weights.dat must contain at least three columns:\n"
            "  column 1 = beta*dV\n"
            "  column 2 = timestep\n"
            "  column 3 = dV in kcal/mol"
        )

    beta_dv = weight_data[:, 0]
    dV = weight_data[:, 2]

    if not np.all(np.isfinite(beta_dv)):
        raise ValueError("Weight file contains NaN or infinite beta*dV values.")

    if not np.all(np.isfinite(dV)):
        raise ValueError("Weight file contains NaN or infinite dV values.")

    weights = np.exp(np.clip(beta_dv, -700.0, 700.0))

    print(f"Weight rows:     {len(weight_data)}")
    print(f"dV all: avg = {np.mean(dV):.10f} std = {np.std(dV):.10f}")

    return weights, dV


def make_edges(values, requested_range, width):
    if width <= 0:
        raise ValueError("Bin width must be > 0.")

    if requested_range is not None:
        low, high = requested_range
    else:
        low = math.floor(np.min(values) / width) * width
        high = math.ceil(np.max(values) / width) * width

        # Add one bin of padding on each side.
        low -= width
        high += width

    if high <= low:
        raise ValueError("Axis maximum must be greater than axis minimum.")

    edges = np.arange(low, high + 0.5 * width, width, dtype=float)

    if len(edges) < 2:
        raise ValueError("Could not construct histogram edges.")

    return edges


def normalize_relative_energy(pmf, emax):
    pmf = np.asarray(pmf, dtype=float).copy()
    finite = np.isfinite(pmf)

    if not np.any(finite):
        raise ValueError(
            "No finite PMF bins remain. Try a lower cutoff or wider bins."
        )

    pmf[finite] -= np.min(pmf[finite])
    pmf[finite] = np.clip(pmf[finite], 0.0, emax)
    pmf[~finite] = emax

    return pmf


def raw_histogram(data, bins_x, bins_y):
    hist, edges_x, edges_y = np.histogram2d(
        data[:, 0],
        data[:, 1],
        bins=(bins_x, bins_y),
    )
    return hist, edges_x, edges_y


def histogram_to_pmf(raw_hist, cutoff, temperature):
    pmf = np.full(raw_hist.shape, np.inf, dtype=float)
    valid = raw_hist >= cutoff

    if not np.any(valid):
        raise ValueError(
            "No histogram bins meet the requested cutoff. "
            "Use wider bins, a lower cutoff, or more frames."
        )

    pmf[valid] = -(KB_KCAL * temperature) * np.log(raw_hist[valid])

    return pmf


def direct_weighted_pmf(data, bins_x, bins_y, weights, cutoff, temperature, emax):
    raw_hist, edges_x, edges_y = raw_histogram(data, bins_x, bins_y)

    weighted_hist, _, _ = np.histogram2d(
        data[:, 0],
        data[:, 1],
        bins=(bins_x, bins_y),
        weights=weights,
    )

    pmf = np.full(weighted_hist.shape, np.inf, dtype=float)
    valid = (raw_hist >= cutoff) & (weighted_hist > 0.0)

    if not np.any(valid):
        raise ValueError(
            "No weighted histogram bins meet the requested cutoff."
        )

    pmf[valid] = -(KB_KCAL * temperature) * np.log(weighted_hist[valid])
    pmf = normalize_relative_energy(pmf, emax)

    return raw_hist, pmf, edges_x, edges_y


def maclaurin_weights(dV, temperature, order):
    beta = 1.0 / (KB_KCAL * temperature)
    beta_dv = beta * dV

    weights = np.zeros_like(beta_dv, dtype=float)

    for n in range(order + 1):
        weights += np.power(beta_dv, n) / float(special.factorial(n))

    return weights


def cumulant_expansion(data, bins_x, bins_y, dV, cutoff, temperature, emax):
    raw_hist, edges_x, edges_y = raw_histogram(data, bins_x, bins_y)

    nbins_x, nbins_y = raw_hist.shape
    beta = 1.0 / (KB_KCAL * temperature)

    # Correct structure:
    # dV_mat[x][y] = [dV_frame1, dV_frame2, ...]
    dV_mat = [
        [[] for _ in range(nbins_y)]
        for _ in range(nbins_x)
    ]

    # np.searchsorted assigns the frame to the same bins used by histogram2d.
    x_idx = np.searchsorted(edges_x, data[:, 0], side="right") - 1
    y_idx = np.searchsorted(edges_y, data[:, 1], side="right") - 1

    # Include data exactly on the final edge in the final bin.
    x_idx[data[:, 0] == edges_x[-1]] = nbins_x - 1
    y_idx[data[:, 1] == edges_y[-1]] = nbins_y - 1

    for i in range(len(data)):
        jx = int(x_idx[i])
        jy = int(y_idx[i])

        if 0 <= jx < nbins_x and 0 <= jy < nbins_y:
            dV_mat[jx][jy].append(float(dV[i]))

    c1 = np.zeros(raw_hist.shape, dtype=float)
    c2 = np.zeros(raw_hist.shape, dtype=float)
    c3 = np.zeros(raw_hist.shape, dtype=float)

    valid = raw_hist >= cutoff

    for jx in range(nbins_x):
        for jy in range(nbins_y):
            if not valid[jx, jy]:
                continue

            values = np.asarray(dV_mat[jx][jy], dtype=float)

            if len(values) == 0:
                continue

            mean1 = np.mean(values)
            mean2 = np.mean(values ** 2)
            mean3 = np.mean(values ** 3)
            std = np.std(values)

            c1[jx, jy] = beta * mean1
            c2[jx, jy] = 0.5 * (beta ** 2) * (std ** 2)
            c3[jx, jy] = (
                (1.0 / 6.0)
                * (beta ** 3)
                * (
                    mean3
                    - 3.0 * mean2 * mean1
                    + 2.0 * (mean1 ** 3)
                )
            )

    base_pmf = histogram_to_pmf(raw_hist, cutoff, temperature)

    correction1 = -(1.0 / beta) * c1
    correction2 = -(1.0 / beta) * c2
    correction3 = -(1.0 / beta) * c3

    pmf_c1 = base_pmf + correction1
    pmf_c2 = base_pmf + correction1 + correction2
    pmf_c3 = base_pmf + correction1 + correction2 + correction3

    finite1 = np.isfinite(pmf_c1)
    finite2 = np.isfinite(pmf_c2)
    finite3 = np.isfinite(pmf_c3)

    if np.any(finite1):
        print(f"pmf_min-c1 = {np.min(pmf_c1[finite1]):.10f}")
    if np.any(finite2):
        print(f"pmf_min-c2 = {np.min(pmf_c2[finite2]):.10f}")
    if np.any(finite3):
        print(f"pmf_min-c3 = {np.min(pmf_c3[finite3]):.10f}")

    pmf_c1 = normalize_relative_energy(pmf_c1, emax)
    pmf_c2 = normalize_relative_energy(pmf_c2, emax)
    pmf_c3 = normalize_relative_energy(pmf_c3, emax)

    return raw_hist, pmf_c1, pmf_c2, pmf_c3, edges_x, edges_y


def write_pmf(filename, pmf, edges_x, edges_y, mask=None):
    """
    Write the 2D PMF to an XVG-style text file.

    If a mask is supplied, masked/background bins are written as NaN
    instead of Emax. This is important because downstream plotting
    scripts otherwise interpret Emax background bins as real high-energy
    states and color them red.
    """
    if mask is None:
        mask = np.zeros(pmf.shape, dtype=bool)

    with open(filename, "w", encoding="utf-8") as handle:
        handle.write("#RC1\tRC2\tPMF(kcal/mol)\n")

        for jx in range(pmf.shape[0]):
            for jy in range(pmf.shape[1]):
                x_value = edges_x[jx]
                y_value = edges_y[jy]

                if mask[jx, jy]:
                    pmf_value = "nan"
                else:
                    pmf_value = f"{pmf[jx, jy]:.8f}"

                handle.write(
                    f"{x_value:.8f}\t"
                    f"{y_value:.8f}\t"
                    f"{pmf_value}\n"
                )


def make_plot_mask(raw_hist, pmf, cutoff, emax):
    """
    White-background plotting rule.

    A bin is white when:
      1. it has fewer than cutoff raw frames, OR
      2. it is non-finite, OR
      3. its displayed free energy has saturated at Emax.

    Rule (3) reproduces the older white-background FEL appearance where
    the maximum-energy/background region was hidden instead of painted red.
    """
    low_population = raw_hist < cutoff
    invalid = ~np.isfinite(pmf)
    saturated = pmf >= (emax - 1.0e-10)

    return low_population | invalid | saturated


def plot_fel(pmf, raw_hist, edges_x, edges_y, args):
    plot_mask = make_plot_mask(
        raw_hist=raw_hist,
        pmf=pmf,
        cutoff=args.cutoff,
        emax=args.Emax,
    )

    masked_pmf = np.ma.array(pmf, mask=plot_mask)

    total_bins = plot_mask.size
    white_bins = int(np.sum(plot_mask))
    colored_bins = total_bins - white_bins
    white_percent = 100.0 * white_bins / total_bins

    print(f"Total FEL bins:       {total_bins}")
    print(f"White/masked bins:    {white_bins}")
    print(f"Colored bins:         {colored_bins}")
    print(f"Percent white:        {white_percent:.2f}%")

    cmap = plt.cm.jet.copy()
    cmap.set_bad(color="white")

    fig, ax = plt.subplots(figsize=(11, 8.5))

    image = ax.imshow(
        masked_pmf.T,
        extent=[
            edges_x[0],
            edges_x[-1],
            edges_y[0],
            edges_y[-1],
        ],
        origin="lower",
        interpolation="bilinear",
        aspect="auto",
        cmap=cmap,
        vmin=0.0,
        vmax=args.Emax,
    )

    cbar = fig.colorbar(
        image,
        ax=ax,
        ticks=np.linspace(0.0, args.Emax, 5),
        fraction=0.046,
        pad=0.04,
    )
    cbar.set_label(
        "Relative free energy (kcal/mol)",
        fontsize=18,
    )
    cbar.ax.tick_params(labelsize=16)

    ax.set_xlim(edges_x[0], edges_x[-1])
    ax.set_ylim(edges_y[0], edges_y[-1])

    ax.set_xlabel(args.xlab, fontsize=18)
    ax.set_ylabel(args.ylab, fontsize=18)
    ax.set_title(args.title, fontsize=24)

    ax.tick_params(axis="both", labelsize=16)

    fig.tight_layout()
    fig.savefig(
        "2D_Free_energy_surface.png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
    plt.close(fig)

    print("FIGURE SAVED: 2D_Free_energy_surface.png")


def plot_weights(weights):
    finite = np.isfinite(weights)

    if not np.any(finite):
        print("Skipping weights.png: no finite weights.")
        return

    fig, ax = plt.subplots(figsize=(11, 8.5))
    ax.hist(weights[finite], bins=100)
    ax.set_yscale("log")
    ax.set_xlabel("Weight", fontsize=18)
    ax.set_ylabel("Count", fontsize=18)
    ax.tick_params(axis="both", labelsize=16)
    fig.tight_layout()
    fig.savefig(
        "weights.png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
    plt.close(fig)

    print("FIGURE SAVED: weights.png")


def main():
    args = parse_args()

    if args.cutoff < 1:
        raise ValueError("-cutoff must be at least 1.")

    if args.T <= 0:
        raise ValueError("-T must be > 0.")

    if args.Emax <= 0:
        raise ValueError("-Emax must be > 0.")

    data = load_coordinates(args.input)
    weights, dV = load_weights(len(data), args)

    bins_x = make_edges(
        values=data[:, 0],
        requested_range=args.Xdim,
        width=args.discX,
    )
    bins_y = make_edges(
        values=data[:, 1],
        requested_range=args.Ydim,
        width=args.discY,
    )

    if args.job == "amdweight_CE":
        (
            raw_hist,
            pmf_c1,
            pmf_c2,
            pmf_c3,
            edges_x,
            edges_y,
        ) = cumulant_expansion(
            data=data,
            bins_x=bins_x,
            bins_y=bins_y,
            dV=dV,
            cutoff=args.cutoff,
            temperature=args.T,
            emax=args.Emax,
        )

        mask_c1 = make_plot_mask(
            raw_hist=raw_hist,
            pmf=pmf_c1,
            cutoff=args.cutoff,
            emax=args.Emax,
        )
        mask_c2 = make_plot_mask(
            raw_hist=raw_hist,
            pmf=pmf_c2,
            cutoff=args.cutoff,
            emax=args.Emax,
        )
        mask_c3 = make_plot_mask(
            raw_hist=raw_hist,
            pmf=pmf_c3,
            cutoff=args.cutoff,
            emax=args.Emax,
        )

        write_pmf(
            f"pmf-c1-{args.input}.xvg",
            pmf_c1,
            edges_x,
            edges_y,
            mask=mask_c1,
        )
        write_pmf(
            f"pmf-c2-{args.input}.xvg",
            pmf_c2,
            edges_x,
            edges_y,
            mask=mask_c2,
        )
        write_pmf(
            f"pmf-c3-{args.input}.xvg",
            pmf_c3,
            edges_x,
            edges_y,
            mask=mask_c3,
        )

        # Keep the second-order cumulant-expansion FEL as the displayed surface.
        final_pmf = pmf_c2

    elif args.job == "amdweight_MC":
        mc_weights = maclaurin_weights(
            dV=dV,
            temperature=args.T,
            order=args.order,
        )

        (
            raw_hist,
            final_pmf,
            edges_x,
            edges_y,
        ) = direct_weighted_pmf(
            data=data,
            bins_x=bins_x,
            bins_y=bins_y,
            weights=mc_weights,
            cutoff=args.cutoff,
            temperature=args.T,
            emax=args.Emax,
        )

        output_mask = make_plot_mask(
            raw_hist=raw_hist,
            pmf=final_pmf,
            cutoff=args.cutoff,
            emax=args.Emax,
        )

        write_pmf(
            f"pmf-{args.input}.xvg",
            final_pmf,
            edges_x,
            edges_y,
            mask=output_mask,
        )

        weights = mc_weights

    elif args.job == "amdweight":
        (
            raw_hist,
            final_pmf,
            edges_x,
            edges_y,
        ) = direct_weighted_pmf(
            data=data,
            bins_x=bins_x,
            bins_y=bins_y,
            weights=weights,
            cutoff=args.cutoff,
            temperature=args.T,
            emax=args.Emax,
        )

        output_mask = make_plot_mask(
            raw_hist=raw_hist,
            pmf=final_pmf,
            cutoff=args.cutoff,
            emax=args.Emax,
        )

        write_pmf(
            f"pmf-{args.input}.xvg",
            final_pmf,
            edges_x,
            edges_y,
            mask=output_mask,
        )

    else:
        raw_hist, edges_x, edges_y = raw_histogram(
            data=data,
            bins_x=bins_x,
            bins_y=bins_y,
        )

        final_pmf = histogram_to_pmf(
            raw_hist=raw_hist,
            cutoff=args.cutoff,
            temperature=args.T,
        )
        final_pmf = normalize_relative_energy(
            pmf=final_pmf,
            emax=args.Emax,
        )

        output_mask = make_plot_mask(
            raw_hist=raw_hist,
            pmf=final_pmf,
            cutoff=args.cutoff,
            emax=args.Emax,
        )

        write_pmf(
            f"pmf-{args.input}.xvg",
            final_pmf,
            edges_x,
            edges_y,
            mask=output_mask,
        )

    plot_fel(
        pmf=final_pmf,
        raw_hist=raw_hist,
        edges_x=edges_x,
        edges_y=edges_y,
        args=args,
    )

    if args.job != "noweight":
        plot_weights(weights)

    print("")
    print("END")


if __name__ == "__main__":
    main()
