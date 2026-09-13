#!/usr/bin/env python3
"""
reweight_full_final_results.py

Create a GaMD-reweighted FINAL_RESULTS-style MMGBSA or MMPBSA report from:

  trials/<trial_name>/results/TCR_XX/raw/full_chain_frame_energies.csv
  trials/<trial_name>/results/TCR_XX/prepared/selected_frame_weights.csv

Outputs go to:
  trials/<trial_name>/results/TCR_XX/reweighted/

Usage from the base MMPBSA project directory:

  python scripts/reweight_full_final_results.py --tcr 06
  python scripts/reweight_full_final_results.py --all

"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd


DEFAULT_TRIAL = Path("trials/<trial_name>")
TCRS = [f"{i:02d}" for i in range(6, 17)]

ENERGY_REL = Path("raw/full_chain_frame_energies.csv")
WEIGHTS_REL = Path("prepared/selected_frame_weights.csv")
OUTPUT_REL = Path("reweighted")

SECTION_RE = re.compile(
    r"^\s*(Complex|Receptor|Ligand|Delta)\s+Energy\s+Terms\s*:?\s*$",
    re.IGNORECASE,
)

SECTION_LABEL = {
    "complex": "Complex",
    "receptor": "Receptor",
    "ligand": "Ligand",
    "delta": "Differences (Complex - Receptor - Ligand)",
}


def norm(x):
    return re.sub(r"[^a-z0-9]+", "_", str(x).strip().lower()).strip("_")


def parse_csv_line(line):
    return next(csv.reader([line]))


def detect_model(line):
    s = line.strip().rstrip(":").upper()
    if "GENERALIZED BORN" in s:
        return "GB"
    if "POISSON BOLTZMANN" in s or "POISSON-BOLTZMANN" in s:
        return "PB"
    return None


def parse_energy_file(path):
    lines = path.read_text(errors="replace").splitlines()
    blocks = {}
    model = "MMPBSA"
    i = 0

    while i < len(lines):
        line = lines[i].strip()

        found_model = detect_model(line)
        if found_model:
            model = found_model
            i += 1
            continue

        m = SECTION_RE.match(line)
        if not m:
            i += 1
            continue

        section = m.group(1).lower()
        i += 1

        while i < len(lines) and not lines[i].strip():
            i += 1

        if i >= len(lines):
            raise ValueError(f"No header after {section} section in {path}")

        header = [x.strip() for x in parse_csv_line(lines[i])]
        i += 1
        rows = []

        while i < len(lines):
            raw = lines[i]
            stripped = raw.strip()

            if not stripped:
                break
            if SECTION_RE.match(stripped) or detect_model(stripped):
                break

            vals = [x.strip() for x in parse_csv_line(raw)]
            if len(vals) != len(header):
                break

            rows.append(vals)
            i += 1

        if not rows:
            raise ValueError(f"No rows found for {model}/{section}")

        df = pd.DataFrame(rows, columns=header)

        for col in df.columns:
            converted = pd.to_numeric(df[col], errors="coerce")
            nonblank = df[col].astype(str).str.strip().ne("")
            if converted[nonblank].notna().all():
                df[col] = converted

        blocks[(model, section)] = df

        while i < len(lines) and not lines[i].strip():
            i += 1

    if not blocks:
        raise ValueError(
            f"Could not parse {path}\n"
            "Expected Complex/Receptor/Ligand/Delta Energy Terms blocks."
        )

    return blocks


def frame_column(df):
    mapping = {norm(c): c for c in df.columns}

    for key in (
        "frame",
        "frame_",
        "frame_number",
        "frame_num",
        "frame_index",
        "frame_1based",
        "mmpbsa_frame_1based",
        "selected_frame",
        "dcd_frame",
        "dcd_frame_1based",
        "dcd_frame_index_0based",
    ):
        if key in mapping:
            return mapping[key]

    hits = [c for c in df.columns if "frame" in norm(c)]
    return hits[0] if len(hits) == 1 else None


def weight_column(df):
    mapping = {norm(c): c for c in df.columns}

    preferred = (
        "normalized_weight",
        "weight_normalized",
        "normalized_gamd_weight",
        "gamd_weight_normalized",
        "reweighting_weight_normalized",
        "frame_weight_normalized",
        "gamd_weight",
        "reweighting_weight",
        "frame_weight",
        "weight",
    )

    for key in preferred:
        if key in mapping:
            return mapping[key], "weight"

    hits = [
        c for c in df.columns
        if "weight" in norm(c) and "log" not in norm(c)
    ]
    if len(hits) == 1:
        return hits[0], "weight"

    log_preferred = (
        "log_weight",
        "logweight",
        "log_gamd_weight",
        "log_reweighting_weight",
        "log_frame_weight",
    )

    for key in log_preferred:
        if key in mapping:
            return mapping[key], "log_weight"

    hits = [
        c for c in df.columns
        if "weight" in norm(c) and "log" in norm(c)
    ]
    if len(hits) == 1:
        return hits[0], "log_weight"

    # TCR GaMD pipeline stores beta*DeltaV directly.
    # beta_dv is dimensionless and is exactly the logarithm of the
    # exponential GaMD reweighting factor: w = exp(beta_dv).
    if "beta_dv" in mapping:
        return mapping["beta_dv"], "log_weight"

    raise ValueError(
        "Could not identify a GaMD weight column.\nColumns:\n  "
        + "\n  ".join(df.columns)
    )


def load_weights(path):
    df = pd.read_csv(path)
    col, mode = weight_column(df)

    w = pd.to_numeric(df[col], errors="raise").to_numpy(dtype=float)

    if mode == "log_weight":
        w = np.exp(w - np.max(w))

    if np.any(~np.isfinite(w)):
        raise ValueError(f"Non-finite values in weight column {col}")
    if np.any(w < 0):
        raise ValueError(f"Negative values in weight column {col}")
    if w.sum() <= 0:
        raise ValueError(f"Weights in {col} sum to zero")

    p = w / w.sum()

    return df, p, col, mode


def align_weights(energy_df, weights_df, p):
    ef = frame_column(energy_df)
    wf = frame_column(weights_df)

    if ef is not None and wf is not None:
        try:
            e = pd.to_numeric(energy_df[ef], errors="raise").to_numpy(dtype=float)
            w = pd.to_numeric(weights_df[wf], errors="raise").to_numpy(dtype=float)

            if len(e) == len(w) and np.array_equal(e, w):
                return p.copy(), f"exact frame order: {ef} == {wf}"

            if len(np.unique(w)) == len(w):
                lookup = {float(frame): float(weight) for frame, weight in zip(w, p)}
                if all(float(frame) in lookup for frame in e):
                    out = np.array([lookup[float(frame)] for frame in e])
                    out /= out.sum()
                    return out, f"exact frame-ID mapping: {ef} -> {wf}"
        except Exception:
            pass

    if len(energy_df) != len(weights_df):
        raise ValueError(
            f"Energy rows ({len(energy_df)}) do not match weight rows "
            f"({len(weights_df)})."
        )

    return p.copy(), "row-order matching"


def weighted_stats(values, p):
    values = np.asarray(values, dtype=float)
    mask = np.isfinite(values) & np.isfinite(p)

    x = values[mask]
    w = p[mask]
    w = w / w.sum()

    mean = float(np.sum(w * x))

    sum_w2 = float(np.sum(w * w))
    ess = 1.0 / sum_w2

    correction = 1.0 - sum_w2

    if len(x) > 1 and correction > 0:
        var = float(np.sum(w * (x - mean) ** 2) / correction)
        sd = math.sqrt(max(var, 0.0))
        sem = sd / math.sqrt(ess)
    else:
        sd = np.nan
        sem = np.nan

    return mean, sd, sem, ess, len(x)


def numeric_energy_columns(df):
    fcol = frame_column(df)

    return [
        c for c in df.columns
        if c != fcol and pd.api.types.is_numeric_dtype(df[c])
    ]


def reconstruct_delta_if_missing(model, blocks):
    if (model, "delta") in blocks:
        return

    keys = [
        (model, "complex"),
        (model, "receptor"),
        (model, "ligand"),
    ]

    if not all(k in blocks for k in keys):
        return

    c = blocks[(model, "complex")]
    r = blocks[(model, "receptor")]
    l = blocks[(model, "ligand")]

    if not (len(c) == len(r) == len(l)):
        raise ValueError("Cannot reconstruct Delta: row counts differ.")

    common = [
        col for col in c.columns
        if col in r.columns
        and col in l.columns
        and pd.api.types.is_numeric_dtype(c[col])
        and pd.api.types.is_numeric_dtype(r[col])
        and pd.api.types.is_numeric_dtype(l[col])
        and "frame" not in norm(col)
    ]

    delta = pd.DataFrame()

    fcol = frame_column(c)
    if fcol:
        delta[fcol] = c[fcol].to_numpy()
    else:
        delta["Frame #"] = np.arange(1, len(c) + 1)

    for col in common:
        delta[col] = (
            c[col].to_numpy(dtype=float)
            - r[col].to_numpy(dtype=float)
            - l[col].to_numpy(dtype=float)
        )

    blocks[(model, "delta")] = delta


def summarize_block(model, section, df, weights_df, p):
    aligned_p, match_mode = align_weights(df, weights_df, p)
    fcol = frame_column(df)

    summary_rows = []
    per_frame = pd.DataFrame({
        "Model": model,
        "Section": section,
        "Frame": (
            df[fcol].to_numpy()
            if fcol is not None
            else np.arange(1, len(df) + 1)
        ),
        "GaMD_normalized_weight": aligned_p,
    })

    for col in numeric_energy_columns(df):
        values = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)

        mean, sd, sem, ess, n = weighted_stats(values, aligned_p)

        summary_rows.append({
            "Model": model,
            "Section": section,
            "Energy Component": col,
            "Unweighted Average": float(np.nanmean(values)),
            "GaMD-Reweighted Average": mean,
            "Weighted Std. Dev.": sd,
            "Weighted Std. Err.": sem,
            "Effective Sample Size": ess,
            "N Frames": n,
            "Frame Matching": match_mode,
        })

        per_frame[col] = values

    return pd.DataFrame(summary_rows), per_frame, match_mode


def delta_qc(model, blocks):
    needed = [
        (model, "complex"),
        (model, "receptor"),
        (model, "ligand"),
        (model, "delta"),
    ]

    if not all(k in blocks for k in needed):
        return []

    c = blocks[(model, "complex")]
    r = blocks[(model, "receptor")]
    l = blocks[(model, "ligand")]
    d = blocks[(model, "delta")]

    if not (len(c) == len(r) == len(l) == len(d)):
        return ["Delta QC skipped: section lengths differ."]

    common = [
        col for col in d.columns
        if col in c.columns
        and col in r.columns
        and col in l.columns
        and pd.api.types.is_numeric_dtype(d[col])
        and pd.api.types.is_numeric_dtype(c[col])
        and pd.api.types.is_numeric_dtype(r[col])
        and pd.api.types.is_numeric_dtype(l[col])
        and "frame" not in norm(col)
    ]

    lines = []

    for col in common:
        calc = (
            c[col].to_numpy(dtype=float)
            - r[col].to_numpy(dtype=float)
            - l[col].to_numpy(dtype=float)
        )
        reported = d[col].to_numpy(dtype=float)

        max_abs = float(np.nanmax(np.abs(calc - reported)))

        lines.append(
            f"{col}: max absolute Delta reconstruction difference = {max_abs:.8g}"
        )

    return lines


def write_dat(summary, path):
    lines = [
        "=" * 82,
        "GaMD-REWEIGHTED FINAL RESULTS",
        "=" * 82,
        "",
        "Generated from MMPBSA.py -eo per-frame energies and selected GaMD weights.",
        "The reported SD/SEM are weighted statistics.",
        "",
    ]

    for model in summary["Model"].drop_duplicates():
        model_label = {
            "GB": "GENERALIZED BORN",
            "PB": "POISSON BOLTZMANN",
            "MMPBSA": "MMPBSA",
        }.get(model, model)

        lines += [model_label + ":", ""]

        mdf = summary[summary["Model"] == model]

        for section in ("complex", "receptor", "ligand", "delta"):
            sdf = mdf[mdf["Section"] == section]

            if sdf.empty:
                continue

            lines += [
                SECTION_LABEL[section] + ":",
                "",
                f"{'Energy Component':<24}"
                f"{'Average':>16}"
                f"{'Std. Dev.':>16}"
                f"{'Std. Err. of Mean':>20}",
                "-" * 76,
            ]

            for _, row in sdf.iterrows():
                lines.append(
                    f"{str(row['Energy Component']):<24}"
                    f"{row['GaMD-Reweighted Average']:>16.4f}"
                    f"{row['Weighted Std. Dev.']:>16.4f}"
                    f"{row['Weighted Std. Err.']:>20.4f}"
                )

            lines.append("")
            lines.append(
                f"Selected frames: {int(sdf['N Frames'].iloc[0])}"
            )
            lines.append(
                f"GaMD effective sample size: "
                f"{sdf['Effective Sample Size'].iloc[0]:.3f}"
            )
            lines.append("")

        lines.append("")

    path.write_text("\n".join(lines) + "\n")


def run_tcr(trial, tcr):
    tcr = str(tcr).zfill(2)

    tcr_dir = trial / "results" / f"TCR_{tcr}"
    energy_file = tcr_dir / ENERGY_REL
    weights_file = tcr_dir / WEIGHTS_REL
    outdir = tcr_dir / OUTPUT_REL

    print("\n" + "=" * 78)
    print(f"TCR {tcr}")
    print("=" * 78)
    print("Energy file :", energy_file)
    print("Weights file:", weights_file)
    print("Output dir  :", outdir)

    if not energy_file.is_file():
        raise FileNotFoundError(f"Missing -eo file:\n{energy_file}")

    if not weights_file.is_file():
        raise FileNotFoundError(f"Missing weights file:\n{weights_file}")

    outdir.mkdir(parents=True, exist_ok=True)

    blocks = parse_energy_file(energy_file)

    models = sorted(set(model for model, _ in blocks))
    for model in models:
        reconstruct_delta_if_missing(model, blocks)

    weights_df, p, wcol, wmode = load_weights(weights_file)
    global_ess = 1.0 / np.sum(p * p)

    print(f"Using weight column: {wcol}")
    print(f"Weight type: {wmode}")
    print(f"N weights: {len(p)}")
    print(f"ESS: {global_ess:.3f}")

    summaries = []
    per_frames = []
    match_info = []

    for (model, section), df in blocks.items():
        s, pf, match = summarize_block(
            model, section, df, weights_df, p
        )
        summaries.append(s)
        per_frames.append(pf)
        match_info.append(f"{model}/{section}: {match}")

    summary = pd.concat(summaries, ignore_index=True)
    per_frame = pd.concat(per_frames, ignore_index=True, sort=False)

    dat_out = outdir / "REWEIGHTED_FINAL_RESULTS_MMPBSA.dat"
    csv_out = outdir / "reweighted_full_chain_components.csv"
    pf_out = outdir / "reweighted_full_chain_per_frame.csv"
    qc_out = outdir / "reweighted_full_chain_QC.txt"

    write_dat(summary, dat_out)
    summary.to_csv(csv_out, index=False)
    per_frame.to_csv(pf_out, index=False)

    qc_lines = [
        f"TCR: {tcr}",
        f"Energy file: {energy_file}",
        f"Weights file: {weights_file}",
        f"Weight column: {wcol}",
        f"Weight type: {wmode}",
        f"N selected weights: {len(p)}",
        f"Normalized weight sum: {p.sum():.12f}",
        f"GaMD ESS: {global_ess:.6f}",
        "",
        "Frame matching:",
        *[f"  {x}" for x in match_info],
        "",
    ]

    for model in models:
        lines = delta_qc(model, blocks)
        if lines:
            qc_lines.append(f"{model} Delta consistency:")
            qc_lines.extend(f"  {x}" for x in lines)
            qc_lines.append("")

    # Print raw vs reweighted Delta TOTAL when present.
    delta_total = summary[
        summary["Section"].eq("delta")
        & summary["Energy Component"].astype(str).map(norm).isin(
            ["total", "delta_total"]
        )
    ]

    if not delta_total.empty:
        qc_lines.append("Delta TOTAL comparison:")
        for _, row in delta_total.iterrows():
            qc_lines.append(
                f"  {row['Model']}: "
                f"raw mean from -eo = {row['Unweighted Average']:.6f}; "
                f"GaMD-reweighted mean = "
                f"{row['GaMD-Reweighted Average']:.6f}"
            )
        qc_lines.append("")

    qc_out.write_text("\n".join(qc_lines) + "\n")

    print("Created:")
    print(" ", dat_out)
    print(" ", csv_out)
    print(" ", pf_out)
    print(" ", qc_out)


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--trial",
        default=str(DEFAULT_TRIAL),
        help="Default: trials/di_colvars_trial1",
    )

    group = parser.add_mutually_exclusive_group(required=True)

    group.add_argument(
        "--tcr",
        help="One TCR, e.g. 06",
    )

    group.add_argument(
        "--all",
        action="store_true",
        help="Run TCRs 06-16",
    )

    args = parser.parse_args()

    trial = Path(args.trial).expanduser().resolve()

    if not trial.is_dir():
        raise FileNotFoundError(f"Trial directory not found:\n{trial}")

    tcrs = TCRS if args.all else [str(args.tcr).zfill(2)]

    failures = []

    for tcr in tcrs:
        try:
            run_tcr(trial, tcr)
        except Exception as exc:
            failures.append((tcr, str(exc)))
            print(f"\nERROR TCR {tcr}:\n{exc}", file=sys.stderr)

            if not args.all:
                raise

    if failures:
        print("\nFailed:")
        for tcr, msg in failures:
            print(f"  TCR {tcr}: {msg}")
        sys.exit(1)


if __name__ == "__main__":
    main()
