#!/usr/bin/env python3

import argparse
import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter

def load_xvg_grid(xvg_file):
    xs, ys, zs = [], [], []

    with open(xvg_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("@"):
                continue

            parts = line.split()
            if len(parts) < 3:
                continue

            x, y, z = map(float, parts[:3])
            xs.append(x)
            ys.append(y)
            zs.append(z)

    xs = np.array(xs)
    ys = np.array(ys)
    zs = np.array(zs)

    x_unique = np.unique(xs)
    y_unique = np.unique(ys)

    x_index = {x: i for i, x in enumerate(x_unique)}
    y_index = {y: i for i, y in enumerate(y_unique)}

    Z = np.full((len(y_unique), len(x_unique)), np.nan)

    for x, y, z in zip(xs, ys, zs):
        Z[y_index[y], x_index[x]] = z

    return x_unique, y_unique, Z

def smooth_masked_grid(Z, sigma=0.8):
    valid = np.isfinite(Z).astype(float)
    filled = np.where(np.isfinite(Z), Z, 0.0)

    smooth_num = gaussian_filter(filled * valid, sigma=sigma)
    smooth_den = gaussian_filter(valid, sigma=sigma)

    Z_smooth = np.divide(
        smooth_num,
        smooth_den,
        out=np.full_like(smooth_num, np.nan),
        where=smooth_den > 1e-8
    )

    Z_smooth[smooth_den < 1e-8] = np.nan
    return Z_smooth

def plot_smooth_fel(x, y, Z, args):
    Z_smooth = smooth_masked_grid(Z, sigma=args.sigma)

    X, Y = np.meshgrid(x, y)

    cmap = plt.cm.jet.copy()
    cmap.set_bad("white")

    fig, ax = plt.subplots(figsize=(8.0, 6.5), dpi=300)

    levels = np.linspace(args.vmin, args.vmax, args.nlevels)

    cf = ax.contourf(
        X, Y, Z_smooth,
        levels=levels,
        cmap=cmap,
        vmin=args.vmin,
        vmax=args.vmax,
        extend="max"
    )

    cbar = fig.colorbar(cf, ax=ax)
    cbar.set_label("Relative free energy (kcal/mol)", fontsize=16)
    cbar.ax.tick_params(labelsize=13)

    ax.set_title(args.title, fontsize=20)
    ax.set_xlabel(args.xlabel, fontsize=17)
    ax.set_ylabel(args.ylabel, fontsize=17)
    ax.tick_params(axis="both", labelsize=13)

    if args.xmin is not None and args.xmax is not None:
        ax.set_xlim(args.xmin, args.xmax)
    if args.ymin is not None and args.ymax is not None:
        ax.set_ylim(args.ymin, args.ymax)

    ax.set_facecolor("white")
    plt.tight_layout()
    plt.savefig(args.output, bbox_inches="tight", facecolor="white")
    plt.close()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--title", required=True)
    parser.add_argument("--xlabel", required=True)
    parser.add_argument("--ylabel", required=True)
    parser.add_argument("--xmin", type=float, default=None)
    parser.add_argument("--xmax", type=float, default=None)
    parser.add_argument("--ymin", type=float, default=None)
    parser.add_argument("--ymax", type=float, default=None)
    parser.add_argument("--vmin", type=float, default=0.0)
    parser.add_argument("--vmax", type=float, default=40.0)
    parser.add_argument("--sigma", type=float, default=0.8)
    parser.add_argument("--nlevels", type=int, default=200)

    args = parser.parse_args()

    x, y, Z = load_xvg_grid(args.input)
    plot_smooth_fel(x, y, Z, args)

if __name__ == "__main__":
    main()
