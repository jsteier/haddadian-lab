#!/usr/bin/env python3
"""
Summarize global RMSD ranges for each of the seven landscape types.

Usage:
    python summarize_FEL_coordinate_ranges.py /path/to/FEL

Run this after generating the coordinate files for all TCRs. Use the global
ranges to choose one common x-axis range per landscape type and one common
peptide y-axis range across all TCRs.
"""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

import numpy as np

COORDINATES = (
    "combined_CDR",
    "CDR1_alpha",
    "CDR2_alpha",
    "CDR3_alpha",
    "CDR1_beta",
    "CDR2_beta",
    "CDR3_beta",
)


def round_up(value: float, increment: float = 0.5) -> float:
    return math.ceil(value / increment) * increment


def load_two_columns(path: Path) -> np.ndarray:
    data = np.loadtxt(path, comments="#", usecols=(0, 1))
    data = np.atleast_2d(data)

    if data.shape[1] != 2:
        raise ValueError(f"{path} did not produce exactly two columns.")

    if not np.isfinite(data).all():
        raise ValueError(f"{path} contains non-finite values.")

    return data


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("fel_root", type=Path)
    args = parser.parse_args()

    fel_root = args.fel_root.expanduser().resolve()
    systems_dir = fel_root / "systems"

    if not systems_dir.is_dir():
        raise FileNotFoundError(f"Systems directory not found: {systems_dir}")

    rows: list[dict[str, object]] = []
    global_y_min = math.inf
    global_y_max = -math.inf

    for coordinate in COORDINATES:
        pattern = f"*_{coordinate}_vs_peptide_RMSD.dat"
        files = sorted(systems_dir.glob(f"*/coordinates/{pattern}"))

        if not files:
            rows.append(
                {
                    "coordinate": coordinate,
                    "n_files": 0,
                    "n_frames": 0,
                    "x_min": math.nan,
                    "x_max": math.nan,
                    "suggested_x_max": math.nan,
                    "y_min": math.nan,
                    "y_max": math.nan,
                }
            )
            continue

        x_values: list[np.ndarray] = []
        y_values: list[np.ndarray] = []

        for path in files:
            data = load_two_columns(path)
            x_values.append(data[:, 0])
            y_values.append(data[:, 1])

        x = np.concatenate(x_values)
        y = np.concatenate(y_values)

        global_y_min = min(global_y_min, float(y.min()))
        global_y_max = max(global_y_max, float(y.max()))

        rows.append(
            {
                "coordinate": coordinate,
                "n_files": len(files),
                "n_frames": int(len(x)),
                "x_min": float(x.min()),
                "x_max": float(x.max()),
                "suggested_x_max": round_up(float(x.max()), 0.5),
                "y_min": float(y.min()),
                "y_max": float(y.max()),
            }
        )

    print(
        "coordinate\tn_files\tn_frames\tx_min\tx_max\t"
        "suggested_x_max\ty_min\ty_max"
    )

    for row in rows:
        print(
            f"{row['coordinate']}\t"
            f"{row['n_files']}\t"
            f"{row['n_frames']}\t"
            f"{row['x_min']:.6f}\t"
            f"{row['x_max']:.6f}\t"
            f"{row['suggested_x_max']:.2f}\t"
            f"{row['y_min']:.6f}\t"
            f"{row['y_max']:.6f}"
        )

    if math.isfinite(global_y_max):
        print()
        print(f"Global peptide RMSD minimum: {global_y_min:.6f} A")
        print(f"Global peptide RMSD maximum: {global_y_max:.6f} A")
        print(
            "Suggested common Y_MAX: "
            f"{round_up(global_y_max, 0.5):.2f} A"
        )


if __name__ == "__main__":
    main()
