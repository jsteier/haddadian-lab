#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd

from common import load_config, tcr_output_dir


def split_csv_blocks(path: Path, require_residue: bool):
    """Find frame-table CSV blocks embedded in MMPBSA -eo/-deo output."""
    lines = path.read_text(errors="replace").splitlines()
    blocks = []
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        low = line.lower()
        is_header = ("frame" in low and "total" in low)
        if require_residue:
            is_header = is_header and ("residue" in low)
        if not is_header:
            i += 1
            continue

        header = next(csv.reader([line]))
        rows = []
        i += 1
        while i < len(lines):
            s = lines[i].strip()
            if not s:
                if rows:
                    break
                i += 1
                continue
            fields = next(csv.reader([s]))
            if len(fields) != len(header):
                if rows:
                    break
                i += 1
                continue
            try:
                float(fields[0])
            except Exception:
                if rows:
                    break
                i += 1
                continue
            rows.append(fields)
            i += 1
        if rows:
            df = pd.DataFrame(rows, columns=[x.strip() for x in header])
            blocks.append(df)
        i += 1
    return blocks


def choose_delta_block(path: Path, require_residue: bool):
    blocks = split_csv_blocks(path, require_residue=require_residue)
    if not blocks:
        raise ValueError(f"No usable frame-level CSV blocks found in {path}")
    # MMPBSA energy dumps conventionally print Complex/Receptor/Ligand/Delta;
    # the delta table is therefore the last compatible frame table.
    return blocks[-1].copy()


def normalize_numeric(df):
    out = df.copy()

    for col in out.columns:

        if str(col).strip().lower() == "residue":
            continue

        try:
            out[col] = pd.to_numeric(
                out[col],
                errors="raise"
            )

        except (ValueError, TypeError):
            # Leave genuinely non-numeric columns unchanged.
            pass

    return out

def total_col(df):
    candidates = [c for c in df.columns if c.strip().upper() == "TOTAL"]
    if candidates:
        return candidates[0]
    candidates = [c for c in df.columns if "TOTAL" in c.upper()]
    if candidates:
        return candidates[-1]
    raise ValueError(f"Could not find TOTAL column. Columns={list(df.columns)}")


def frame_col(df):
    for c in df.columns:
        if "FRAME" in c.upper():
            return c
    return df.columns[0]


def residue_col(df):
    for c in df.columns:
        if "RESIDUE" in c.upper():
            return c
    raise ValueError("Could not find residue column.")


def normalized_weights(beta_dv):
    logw = np.asarray(beta_dv, dtype=float)
    if not np.isfinite(logw).all():
        raise ValueError("beta*dV contains NaN/Inf.")
    shifted = logw - np.max(logw)
    w = np.exp(shifted)
    w /= np.sum(w)
    return w


def weighted_summary(values, w):
    x = np.asarray(values, dtype=float)
    if len(x) != len(w):
        raise ValueError("Observable/weight length mismatch.")
    if not np.isfinite(x).all():
        raise ValueError("Observable contains NaN/Inf.")
    mean = float(np.sum(w * x))
    variance = float(np.sum(w * (x - mean) ** 2))
    return mean, math.sqrt(max(0.0, variance))


def align_energy_frames(df, weights):
    fc = frame_col(df)
    unique_frames = list(dict.fromkeys(df[fc].tolist()))
    if len(unique_frames) != len(weights):
        raise ValueError(
            f"MMPBSA output has {len(unique_frames)} unique frames but selected "
            f"GaMD weight table has {len(weights)} rows."
        )
    frame_to_order = {frame: i for i, frame in enumerate(unique_frames)}
    out = df.copy()
    out["_sample_order_0based"] = out[fc].map(frame_to_order)
    return out


def residue_index_from_label(value):
    # Common MMPBSA labels include ARG:123, ARG 123, or 123.
    hits = re.findall(r"(\d+)", str(value))
    if not hits:
        raise ValueError(f"Could not parse Amber residue index from {value!r}")
    return int(hits[-1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--tcr", required=True)
    args = ap.parse_args()

    cfg, config_path = load_config(args.config)
    tcr = str(args.tcr).zfill(2)
    outdir = tcr_output_dir(config_path, tcr)
    prepdir = outdir / "prepared"
    rawdir = outdir / "raw"
    rwdir = outdir / "reweighted"
    rwdir.mkdir(parents=True, exist_ok=True)

    weights = pd.read_csv(prepdir / "selected_frame_weights.csv")
    w = normalized_weights(weights["beta_dv"].to_numpy())
    ess = float(1.0 / np.sum(w ** 2))
    ess_fraction = ess / len(w)

    qc = {
        "tcr": tcr,
        "n_frames": int(len(w)),
        "effective_sample_size": ess,
        "ess_fraction": ess_fraction,
        "ess_fraction_warning_threshold": float(cfg["gamd"].get("ess_fraction_warning", 0.10)),
        "ess_warning": bool(ess_fraction < float(cfg["gamd"].get("ess_fraction_warning", 0.10))),
        "max_normalized_weight": float(np.max(w)),
    }

    # ------------------------------------------------------------------
    # 1) Full-chain MM/GBSA
    # ------------------------------------------------------------------
    full = normalize_numeric(
        choose_delta_block(rawdir / "full_chain_frame_energies.csv", require_residue=False)
    )
    full = align_energy_frames(full, weights)

    component_rows = []
    for col in full.columns:
        if col.startswith("_") or "FRAME" in col.upper():
            continue
        series = pd.to_numeric(full[col], errors="coerce")
        if series.notna().all():
            mean, sd = weighted_summary(series.to_numpy(), w)
            component_rows.append({
                "tcr": tcr,
                "component": col,
                "reweighted_mean_kcal_mol": mean,
                "reweighted_sd_kcal_mol": sd,
                "n_frames": len(w),
                "effective_sample_size": ess,
                "ess_fraction": ess_fraction,
            })

    full_summary = pd.DataFrame(component_rows)
    full_summary.to_csv(rwdir / "full_chain_reweighted_components.csv", index=False)

    tc = total_col(full)
    total_mean, total_sd = weighted_summary(pd.to_numeric(full[tc]).to_numpy(), w)
    pd.DataFrame([{
        "tcr": tcr,
        "reweighted_MMGBSA_TOTAL_kcal_mol": total_mean,
        "reweighted_SD_kcal_mol": total_sd,
        "n_frames": len(w),
        "effective_sample_size": ess,
        "ess_fraction": ess_fraction,
        "max_normalized_weight": float(np.max(w)),
    }]).to_csv(rwdir / "full_chain_reweighted_summary.csv", index=False)

    # ------------------------------------------------------------------
    # 2) Interface residue decomposition
    # ------------------------------------------------------------------
    decomp = normalize_numeric(
        choose_delta_block(rawdir / "interface_decomp_frame_energies.csv", require_residue=True)
    )
    decomp = align_energy_frames(decomp, weights)
    rc = residue_col(decomp)
    decomp["amber_residue_index_1based"] = decomp[rc].map(residue_index_from_label)

    mapping = pd.read_csv(prepdir / "interface_residues_amber_mapping.csv")
    mapping = mapping.set_index("amber_residue_index_1based")

    numeric_cols = []
    for col in decomp.columns:
        if col in {rc, "amber_residue_index_1based", "_sample_order_0based"}:
            continue
        if "FRAME" in col.upper():
            continue
        trial = pd.to_numeric(decomp[col], errors="coerce")
        if trial.notna().all():
            numeric_cols.append(col)

    residue_rows = []
    for amber_idx, group in decomp.groupby("amber_residue_index_1based", sort=True):
        group = group.sort_values("_sample_order_0based")
        if len(group) != len(w):
            raise ValueError(
                f"Residue {amber_idx} has {len(group)} decomposition rows; expected {len(w)}."
            )
        if amber_idx not in mapping.index:
            raise ValueError(f"Amber residue {amber_idx} is not in interface mapping.")
        meta = mapping.loc[amber_idx]
        row = {
            "tcr": tcr,
            "amber_residue_index_1based": int(amber_idx),
            "segid": meta["segid"],
            "resid": int(meta["resid"]),
            "resname": meta["resname"],
            "forced_cdr": bool(meta["forced_cdr"]),
            "complete_peptide": bool(meta["complete_peptide"]),
            "persistent_contact_partner": bool(meta["persistent_contact_partner"]),
            "n_frames": len(w),
            "effective_sample_size": ess,
            "ess_fraction": ess_fraction,
        }
        for col in numeric_cols:
            values = pd.to_numeric(group[col]).to_numpy()
            mean, sd = weighted_summary(values, w)
            slug = re.sub(r"[^A-Za-z0-9]+", "_", col).strip("_")
            row[f"{slug}_reweighted_mean_kcal_mol"] = mean
            row[f"{slug}_reweighted_sd_kcal_mol"] = sd
        residue_rows.append(row)

    residue_summary = pd.DataFrame(residue_rows)
    residue_summary.to_csv(
        rwdir / "interface_residue_decomposition_reweighted.csv", index=False
    )

    (rwdir / "reweighting_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    print(json.dumps(qc, indent=2))
    print(f"Full-chain reweighted TOTAL: {total_mean:.6f} kcal/mol")
    print(f"Interface residues reweighted: {len(residue_summary)}")


if __name__ == "__main__":
    main()
