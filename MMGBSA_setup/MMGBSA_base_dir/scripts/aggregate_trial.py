#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from common import load_config, trial_output_dir


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()

    cfg, config_path = load_config(args.config)
    outroot = trial_output_dir(config_path)
    tcrs = [str(x).zfill(2) for x in cfg["tcrs"]]

    full_rows = []
    decomp_rows = []
    qc_rows = []
    missing = []

    for tcr in tcrs:
        tdir = outroot / f"TCR_{tcr}" / "reweighted"
        full = tdir / "full_chain_reweighted_summary.csv"
        decomp = tdir / "interface_residue_decomposition_reweighted.csv"
        qc = tdir / "reweighting_qc.json"
        if not (full.is_file() and decomp.is_file() and qc.is_file()):
            missing.append(tcr)
            continue
        full_rows.append(pd.read_csv(full))
        decomp_rows.append(pd.read_csv(decomp))
        qc_rows.append(json.loads(qc.read_text()))

    if missing:
        raise FileNotFoundError(
            "Missing completed reweighted outputs for TCRs: " + ", ".join(missing)
        )

    combined = outroot / "combined"
    combined.mkdir(parents=True, exist_ok=True)

    pd.concat(full_rows, ignore_index=True).to_csv(
        combined / "trial_full_chain_reweighted_MMGBSA.csv", index=False
    )
    pd.concat(decomp_rows, ignore_index=True).to_csv(
        combined / "trial_interface_residue_reweighted_MMGBSA_long.csv", index=False
    )
    pd.DataFrame(qc_rows).to_csv(
        combined / "trial_reweighting_QC.csv", index=False
    )

    print(f"Combined outputs written to: {combined}")


if __name__ == "__main__":
    main()
