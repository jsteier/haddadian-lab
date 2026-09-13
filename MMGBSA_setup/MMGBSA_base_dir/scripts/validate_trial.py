#!/usr/bin/env python3
from __future__ import annotations

import argparse
import glob
from pathlib import Path

import pandas as pd

from common import cdr_path, load_config, path_for


REQUIRED_PATHS = [
    "psf",
    "dcd",
    "complex_reference_pdb",
    "solvated_prmtop",
    "complex_prmtop",
    "receptor_prmtop",
    "ligand_prmtop",
]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()

    cfg, config_path = load_config(args.config)
    tcrs = [str(x) for x in cfg["tcrs"]]

    cdr_file = cdr_path(cfg, config_path)
    if not cdr_file.is_file():
        raise FileNotFoundError(f"Missing CDR table: {cdr_file}")
    cdr = pd.read_csv(cdr_file, dtype={"tcr": str})
    needed = {"tcr","chain","segid","cdr","start_resid","end_resid"}
    missing = needed - set(cdr.columns)
    if missing:
        raise ValueError(f"CDR table missing columns: {sorted(missing)}")

    problems = []
    resolved_rows = []
    for tcr in tcrs:
        for key in REQUIRED_PATHS:
            p = path_for(cfg, config_path, key, tcr)
            resolved_rows.append((tcr, key, str(p)))
            if not p.is_file():
                problems.append(f"{tcr}: missing {key}: {p}")

        sub = cdr.loc[cdr["tcr"].astype(str).str.zfill(2) == str(tcr).zfill(2)]
        if len(sub) != 6:
            problems.append(f"{tcr}: expected 6 CDR rows, found {len(sub)}")

        source = cfg["gamd"]["weight_source"]
        if source == "weights_dat":
            p = path_for(cfg, config_path, "weights_dat", tcr)
            if not p.is_file():
                problems.append(f"{tcr}: missing weights_dat: {p}")
        elif source == "namd_logs":
            pattern = str(path_for(cfg, config_path, "gamd_log_glob", tcr))
            hits = glob.glob(pattern)
            if not hits:
                problems.append(f"{tcr}: no NAMD logs matched: {pattern}")
        else:
            problems.append(f"Unknown gamd.weight_source={source}")

    if problems:
        print("PRE-FLIGHT FAILED")
        for item in problems:
            print(" -", item)
        raise SystemExit(2)

    print(f"Pre-flight passed for {len(tcrs)} TCRs.")
    print(f"Config: {config_path}")
    print(f"CDR ranges: {cdr_file}")
    print("\nResolved topology/input paths:")
    for tcr, key, path in resolved_rows:
        if key in {
            "complex_reference_pdb", "solvated_prmtop", "complex_prmtop",
            "receptor_prmtop", "ligand_prmtop"
        }:
            print(f"  TCR {tcr:>2} | {key:<22} | {path}")


if __name__ == "__main__":
    main()
