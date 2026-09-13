#!/usr/bin/env python3
from __future__ import annotations

import argparse
import glob
import json
import math
import re
from collections import Counter
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import pandas as pd
import parmed as pmd
from MDAnalysis.lib.distances import capped_distance

from common import (
    KB_KCAL_PER_MOL_K,
    cdr_path,
    format_print_res,
    frame_dt_ns,
    frame_step,
    frame_time_ns,
    load_config,
    path_for,
    tcr_output_dir,
)


AMD_RE = re.compile(
    r"ACCELERATED MD:\s+STEP\s+(?P<step>\d+)\s+"
    r"dV\s+(?P<dv>[-+0-9.eE]+)"
)


def select_frame_plan(cfg, universe):
    n = len(universe.trajectory)
    times = np.array([frame_time_ns(cfg, i) for i in range(n)], dtype=float)

    start_ns = float(cfg["analysis"]["start_ns"])
    stop_val = cfg["analysis"].get("stop_ns")
    stop_ns = float(stop_val) if stop_val is not None else float(times[-1])

    eligible = np.where((times >= start_ns - 1e-12) & (times <= stop_ns + 1e-12))[0]
    if len(eligible) == 0:
        raise ValueError(
            f"No DCD frames fall in requested window {start_ns} to {stop_ns} ns. "
            f"Trajectory spans {times[0]:.6f} to {times[-1]:.6f} ns."
        )

    raw_dt = frame_dt_ns(cfg)
    wanted = float(cfg["analysis"]["sample_every_ns"])
    stride = max(1, int(round(wanted / raw_dt)))
    actual = stride * raw_dt

    selected = eligible[::stride]
    if len(selected) < 2:
        raise ValueError("Fewer than two MM/GBSA snapshots selected.")

    return eligible, selected, raw_dt, actual, times

def format_amber_mask(indices):
    """
    Convert 1-based Amber residue indices to an Amber mask.

    Example:
        [1,2,3,7,8,12] -> ':1-3,7-8,12'
    """
    values = sorted(set(int(x) for x in indices))

    if not values:
        raise ValueError("Cannot make Amber mask from empty residue list.")

    groups = []
    start = prev = values[0]

    for value in values[1:]:
        if value == prev + 1:
            prev = value
            continue

        groups.append(
            str(start) if start == prev
            else f"{start}-{prev}"
        )

        start = prev = value

    groups.append(
        str(start) if start == prev
        else f"{start}-{prev}"
    )

    return ":" + ",".join(groups)

def load_weight_table(cfg, config_path, tcr):
    temperature = float(cfg["gamd"]["temperature_K"])
    source = str(cfg["gamd"]["weight_source"])

    if source == "weights_dat":
        path = path_for(cfg, config_path, "weights_dat", tcr)

        raw = pd.read_csv(
            path,
            sep=r"\s+",
            comment="#",
            header=None,
            names=["beta_dv", "step", "dv_kcal_mol"],
            usecols=[0, 1, 2],
        )

        raw["step"] = raw["step"].astype(int)
        raw["beta_dv"] = raw["beta_dv"].astype(float)
        raw["dv_kcal_mol"] = raw["dv_kcal_mol"].astype(float)

        return (
            raw
            .drop_duplicates("step", keep="last")
            .sort_values("step")
            .reset_index(drop=True)
        )

    if source == "namd_logs":
        pattern = str(
            path_for(
                cfg,
                config_path,
                "gamd_log_glob",
                tcr,
            )
        )

        # Natural sorting is important:
        # npt1, npt2, ..., npt8 rather than arbitrary filesystem order.
        def natural_sort_key(path):
            name = Path(path).name

            return [
                int(x) if x.isdigit() else x.lower()
                for x in re.split(r"(\d+)", name)
            ]

        paths = sorted(
            glob.glob(pattern),
            key=natural_sort_key,
        )

        if not paths:
            raise FileNotFoundError(
                f"No NAMD logs matched {pattern}"
            )

        mode = str(
            cfg["gamd"].get(
                "log_step_mode",
                "continuous",
            )
        )

        all_segments = []
        cumulative_offset = 0

        for file_number, p in enumerate(paths, start=1):
            segment_rows = []

            # Read in binary mode so isolated NUL/binary characters in a NAMD
            # log cannot prevent otherwise valid ACCELERATED MD lines from
            # being parsed. Only NUL bytes are removed before decoding.
            with open(p, "rb") as handle:
                for raw_line in handle:
                    line = raw_line.replace(
                        b"\x00",
                        b"",
                    ).decode(
                        "utf-8",
                        errors="replace",
                    )

                    match = AMD_RE.search(line)

                    if match is None:
                        continue

                    raw_step = int(
                        match.group("step")
                    )

                    dv = float(
                        match.group("dv")
                    )

                    beta_dv = (
                        dv
                        / (
                            KB_KCAL_PER_MOL_K
                            * temperature
                        )
                    )

                    segment_rows.append(
                        {
                            "raw_step": raw_step,
                            "dv_kcal_mol": dv,
                            "beta_dv": beta_dv,
                        }
                    )

            if not segment_rows:
                raise ValueError(
                    f"No ACCELERATED MD records found in {p}"
                )

            segment = pd.DataFrame(
                segment_rows
            )

            raw_first = int(
                segment["raw_step"].min()
            )

            raw_last = int(
                segment["raw_step"].max()
            )

            if mode == "reset_each_file":
                # npt1 gets offset 0
                # npt2 gets +12,500,000
                # npt3 gets +25,000,000
                # etc.
                segment["step"] = (
                    segment["raw_step"]
                    + cumulative_offset
                )

                print(
                    f"GaMD log {file_number}: "
                    f"{Path(p).name} | "
                    f"raw {raw_first:,}-{raw_last:,} | "
                    f"offset {cumulative_offset:,} | "
                    f"global "
                    f"{segment['step'].min():,}-"
                    f"{segment['step'].max():,}"
                )

                # For the current NAMD/GaMD runs, each restarted log spans
                # raw STEP 0 through raw STEP 12,500,000.
                cumulative_offset += raw_last

            elif mode == "continuous":
                segment["step"] = (
                    segment["raw_step"]
                )

            else:
                raise ValueError(
                    "gamd.log_step_mode must be "
                    "'continuous' or 'reset_each_file'"
                )

            segment["source_log"] = str(p)
            segment["log_number"] = file_number

            all_segments.append(
                segment
            )

        # Concatenate only after ALL log files have been parsed.
        df = pd.concat(
            all_segments,
            ignore_index=True,
        )

        # Consecutive restart logs can both contain the exact boundary:
        # e.g. npt1 STEP 12,500,000 and npt2 STEP 0 both correspond
        # to global STEP 12,500,000.
        duplicates = df["step"].duplicated(
            keep=False
        )

        if duplicates.any():
            duplicate_steps = sorted(
                df.loc[
                    duplicates,
                    "step",
                ]
                .unique()
                .tolist()
            )

            print(
                "Removing duplicated restart-boundary "
                "GaMD steps:",
                duplicate_steps,
            )

            df = df.drop_duplicates(
                "step",
                keep="last",
            )

        return (
            df
            .sort_values("step")
            .reset_index(drop=True)
        )

    raise ValueError(
        "gamd.weight_source must be "
        "'weights_dat' or 'namd_logs'"
    )

def pair_selected_weights(cfg, selected_frames, weight_table):
    match_by = str(cfg["gamd"].get("match_by", "step"))
    rows = []
    if match_by == "step":
        lookup = weight_table.set_index("step")
        missing = []
        for order, frame_index in enumerate(selected_frames, start=1):
            step = frame_step(cfg, int(frame_index))
            if step not in lookup.index:
                missing.append(step)
                continue
            rec = lookup.loc[step]
            if isinstance(rec, pd.DataFrame):
                rec = rec.iloc[-1]
            rows.append({
                "sample_order": order,
                "dcd_frame_index_0based": int(frame_index),
                "mmpbsa_frame_1based": int(frame_index) + 1,
                "step": int(step),
                "time_ns": frame_time_ns(cfg, int(frame_index)),
                "beta_dv": float(rec["beta_dv"]),
                "dv_kcal_mol": float(rec["dv_kcal_mol"]),
            })
        if missing:
            preview = ", ".join(map(str, missing[:10]))
            raise ValueError(
                f"{len(missing)} selected DCD frame timesteps have no exact GaMD weight. "
                f"First missing steps: {preview}. Check first_frame_step, DCD frequency, "
                "and that weights/logs cover the same concatenated trajectory."
            )
        return pd.DataFrame(rows)

    if match_by == "row":
        if len(weight_table) < max(selected_frames) + 1:
            raise ValueError("Weight table has fewer rows than DCD frames required by row matching.")
        wt = weight_table.reset_index(drop=True)
        for order, frame_index in enumerate(selected_frames, start=1):
            rec = wt.iloc[int(frame_index)]
            rows.append({
                "sample_order": order,
                "dcd_frame_index_0based": int(frame_index),
                "mmpbsa_frame_1based": int(frame_index) + 1,
                "step": int(rec["step"]),
                "time_ns": frame_time_ns(cfg, int(frame_index)),
                "beta_dv": float(rec["beta_dv"]),
                "dv_kcal_mol": float(rec["dv_kcal_mol"]),
            })
        return pd.DataFrame(rows)

    raise ValueError(f"Unsupported gamd.match_by={match_by}")


def residue_key(residue):
    return (str(residue.segid), int(residue.resid), str(residue.resname))


def discover_interface(cfg, universe, eligible_frames, cdr_df, tcr):
    seg = cfg["system"]["segments"]
    tcr_segids = [seg["tcr_alpha"], seg["tcr_beta"]]
    pmhc_segids = [seg["mhc_alpha"], seg["mhc_beta"], seg["peptide"]]
    cutoff = float(cfg["interface"]["contact_cutoff_A"])
    persistence = float(cfg["interface"]["minimum_occupancy_fraction"])
    interface_step = int(cfg["analysis"].get("interface_frame_step", 1))
    frames = eligible_frames[::interface_step]
    if len(frames) == 0:
        raise ValueError("No interface-discovery frames selected.")

    tcr_sel = universe.select_atoms(
        f"segid {' '.join(tcr_segids)} and not name H*"
    )
    pmhc_sel = universe.select_atoms(
        f"segid {' '.join(pmhc_segids)} and not name H*"
    )
    if len(tcr_sel) == 0 or len(pmhc_sel) == 0:
        raise ValueError(
            f"Empty heavy-atom selection: TCR={len(tcr_sel)}, pMHC={len(pmhc_sel)}. "
            "Check segment names."
        )

    tcr_keys = [residue_key(atom.residue) for atom in tcr_sel]
    pmhc_keys = [residue_key(atom.residue) for atom in pmhc_sel]
    counts = Counter()

    for frame_index in frames:
        universe.trajectory[int(frame_index)]
        pairs = capped_distance(
            tcr_sel.positions,
            pmhc_sel.positions,
            max_cutoff=cutoff,
            box=None,
            return_distances=False,
        )
        frame_pairs = {
            (tcr_keys[int(i)], pmhc_keys[int(j)])
            for i, j in pairs
        }
        counts.update(frame_pairs)

    n_frames = len(frames)
    retained_pairs = []
    interface_keys = set()

    for (left, right), n_contact in counts.items():
        occ = n_contact / n_frames
        if occ + 1e-15 >= persistence:
            interface_keys.add(left)
            interface_keys.add(right)
            retained_pairs.append({
                "tcr_segid": left[0],
                "tcr_resid": left[1],
                "tcr_resname": left[2],
                "pmhc_segid": right[0],
                "pmhc_resid": right[1],
                "pmhc_resname": right[2],
                "n_contact_frames": int(n_contact),
                "n_analyzed_frames": int(n_frames),
                "occupancy_fraction": float(occ),
            })

    # Force all six CDR loops.
    sub = cdr_df.loc[cdr_df["tcr"].astype(str).str.zfill(2) == str(tcr).zfill(2)].copy()
    if len(sub) != 6:
        raise ValueError(f"TCR {tcr}: expected six CDR rows, found {len(sub)}.")
    by_sr = {}
    for res in universe.residues:
        by_sr.setdefault((str(res.segid), int(res.resid)), residue_key(res))

    forced_cdr = set()
    for _, row in sub.iterrows():
        segid = str(row["segid"])
        for resid in range(int(row["start_resid"]), int(row["end_resid"]) + 1):
            key = by_sr.get((segid, resid))
            if key is None:
                raise ValueError(f"TCR {tcr}: CDR residue missing from PSF: {segid}:{resid}")
            interface_keys.add(key)
            forced_cdr.add(key)

    # Force complete peptide.
    peptide_keys = set()
    if bool(cfg["interface"].get("include_complete_peptide", True)):
        pep = universe.select_atoms(f"segid {seg['peptide']}")
        if len(pep) == 0:
            raise ValueError("Complete-peptide selection is empty.")
        for res in pep.residues:
            key = residue_key(res)
            interface_keys.add(key)
            peptide_keys.add(key)

    rows = []
    for key in sorted(interface_keys, key=lambda x: (x[0], x[1], x[2])):
        rows.append({
            "segid": key[0],
            "resid": key[1],
            "resname": key[2],
            "forced_cdr": key in forced_cdr,
            "complete_peptide": key in peptide_keys,
            "persistent_contact_partner": key not in forced_cdr and key not in peptide_keys,
        })

    return (
        pd.DataFrame(rows),
        pd.DataFrame(retained_pairs).sort_values(
            ["occupancy_fraction","tcr_segid","tcr_resid"],
            ascending=[False, True, True]
        ) if retained_pairs else pd.DataFrame(columns=[
            "tcr_segid","tcr_resid","tcr_resname","pmhc_segid","pmhc_resid",
            "pmhc_resname","n_contact_frames","n_analyzed_frames","occupancy_fraction"
        ]),
        frames,
    )


def map_interface_to_amber(cfg, config_path, tcr, interface_df):
    ref_pdb = path_for(cfg, config_path, "complex_reference_pdb", tcr)
    complex_prmtop = path_for(cfg, config_path, "complex_prmtop", tcr)

    u = mda.Universe(str(ref_pdb))
    seg = cfg["system"]["segments"]
    biological = [
        seg["mhc_alpha"], seg["mhc_beta"], seg["tcr_alpha"],
        seg["tcr_beta"], seg["peptide"]
    ]
    selected = u.select_atoms(f"segid {' '.join(biological)}")
    residues = selected.residues

    parm = pmd.load_file(str(complex_prmtop))
    if len(residues) != len(parm.residues):
        raise ValueError(
            f"Complex reference PDB has {len(residues)} biological residues but "
            f"complex prmtop has {len(parm.residues)} residues. These files must "
            "represent the same unsolvated A-E complex in the same residue order."
        )

    mapping_rows = []
    lookup = {}
    for amber_index, (res, amber_res) in enumerate(zip(residues, parm.residues), start=1):
        key = (str(res.segid), int(res.resid))
        if key in lookup:
            raise ValueError(f"Duplicate segid/resid in complex reference PDB: {key}")
        lookup[key] = amber_index
        mapping_rows.append({
            "amber_residue_index_1based": amber_index,
            "segid": str(res.segid),
            "resid": int(res.resid),
            "pdb_resname": str(res.resname),
            "prmtop_resname": str(amber_res.name),
        })

    mapped = interface_df.copy()
    mapped["amber_residue_index_1based"] = [
        lookup.get((str(s), int(r))) for s, r in zip(mapped["segid"], mapped["resid"])
    ]
    if mapped["amber_residue_index_1based"].isna().any():
        bad = mapped.loc[mapped["amber_residue_index_1based"].isna(), ["segid","resid"]]
        raise ValueError(f"Interface residues missing from Amber mapping:\n{bad.to_string(index=False)}")
    mapped["amber_residue_index_1based"] = mapped["amber_residue_index_1based"].astype(int)
    mapped = mapped.sort_values("amber_residue_index_1based").reset_index(drop=True)
    return pd.DataFrame(mapping_rows), mapped


def format_amber_mask(indices):
    """
    Convert 1-based Amber residue indices to an Amber mask.

    Example:
        [1, 2, 3, 7, 8, 12] -> ':1-3,7-8,12'
    """
    values = sorted(set(int(x) for x in indices))

    if not values:
        raise ValueError("Cannot make Amber mask from an empty residue list.")

    groups = []
    start = prev = values[0]

    for value in values[1:]:
        if value == prev + 1:
            prev = value
            continue

        groups.append(
            str(start) if start == prev else f"{start}-{prev}"
        )
        start = prev = value

    groups.append(
        str(start) if start == prev else f"{start}-{prev}"
    )

    return ":" + ",".join(groups)


def write_inputs(
    cfg,
    selected_weights,
    residue_map,
    interface_mapped,
    outdir
):
    startframe = int(
        selected_weights["mmpbsa_frame_1based"].iloc[0]
    )
    endframe = int(
        selected_weights["mmpbsa_frame_1based"].iloc[-1]
    )

    dcd_indices = selected_weights[
        "dcd_frame_index_0based"
    ].to_numpy()

    if len(dcd_indices) > 1:
        diffs = np.diff(dcd_indices)

        if not np.all(diffs == diffs[0]):
            raise ValueError(
                "Selected MM/GBSA frames are not a regular DCD interval."
            )

        interval = int(diffs[0])

    else:
        interval = 1

    # EXPLICIT RECEPTOR / LIGAND MASKS

    seg = cfg["system"]["segments"]

    receptor_segids = {
        str(seg["tcr_alpha"]),
        str(seg["tcr_beta"]),
    }

    ligand_segids = {
        str(seg["mhc_alpha"]),
        str(seg["mhc_beta"]),
        str(seg["peptide"]),
    }

    receptor_indices = (
        residue_map.loc[
            residue_map["segid"].astype(str).isin(
                receptor_segids
            ),
            "amber_residue_index_1based"
        ]
        .astype(int)
        .tolist()
    )

    ligand_indices = (
        residue_map.loc[
            residue_map["segid"].astype(str).isin(
                ligand_segids
            ),
            "amber_residue_index_1based"
        ]
        .astype(int)
        .tolist()
    )

    if not receptor_indices:
        raise ValueError(
            "No receptor residues found for TCR chains C+D."
        )

    if not ligand_indices:
        raise ValueError(
            "No ligand residues found for pMHC chains A+B+E."
        )

    if (
        len(receptor_indices) + len(ligand_indices)
        != len(residue_map)
    ):
        raise ValueError(
            "Receptor + ligand residues do not reconstruct "
            "the complete A+B+C+D+E complex."
        )

    receptor_mask = format_amber_mask(
        receptor_indices
    )

    ligand_mask = format_amber_mask(
        ligand_indices
    )

    print(
        "MMPBSA receptor mask (TCR C+D):",
        receptor_mask
    )

    print(
        "MMPBSA ligand mask (pMHC A+B+E):",
        ligand_mask
    )

    # MM/GBSA SETTINGS

    igb = int(cfg["mmgbsa"]["igb"])
    saltcon = float(cfg["mmgbsa"]["saltcon"])

    # Dielectric values are kept as trial metadata here.
    # They are NOT written into MMPBSA.py's high-level &gb block because
    # this Amber/MMPBSA.py version does not expose intdiel/extdiel there.
    intdiel = float(
        cfg["mmgbsa"].get("intdiel", 1.0)
    )
    extdiel = float(
        cfg["mmgbsa"].get("extdiel", 80.0)
    )

    entropy = int(
        cfg["mmgbsa"].get("entropy", 0)
    )

    common = f"""&general
  startframe={startframe},
  endframe={endframe},
  interval={interval},
  verbose=1,
  keep_files=0,
  entropy={entropy},
  receptor_mask='{receptor_mask}',
  ligand_mask='{ligand_mask}',
/
&gb
  igb={igb},
  saltcon={saltcon:.6f},
/
"""

    # FULL-CHAIN MM/GBSA INPUT

    full_in = outdir / "full_chain_mmgbsa.in"
    full_in.write_text(common)

    # INTERFACE DECOMPOSITION INPUT

    amber_indices = (
        interface_mapped[
            "amber_residue_index_1based"
        ]
        .astype(int)
        .tolist()
    )

    print_res = format_print_res(
        amber_indices
    )

    idecomp = int(
        cfg["mmgbsa"].get("idecomp", 1)
    )

    dec_verbose = int(
        cfg["mmgbsa"].get("dec_verbose", 0)
    )

    decomp = common + f"""&decomp
  idecomp={idecomp},
  dec_verbose={dec_verbose},
  print_res="{print_res}",
/
"""

    decomp_in = (
        outdir
        / "interface_decomp_mmgbsa.in"
    )

    decomp_in.write_text(decomp)

    (
        outdir
        / "interface_print_res.txt"
    ).write_text(
        print_res + "\n"
    )

    return {
        "startframe": startframe,
        "endframe": endframe,
        "interval": interval,
        "igb": igb,
        "saltcon": saltcon,
        "intdiel": intdiel,
        "extdiel": extdiel,
        "receptor_mask": receptor_mask,
        "ligand_mask": ligand_mask,
        "print_res": print_res,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--tcr", required=True)
    args = ap.parse_args()

    cfg, config_path = load_config(args.config)
    tcr = str(args.tcr).zfill(2)
    if tcr not in [str(x).zfill(2) for x in cfg["tcrs"]]:
        raise ValueError(f"TCR {tcr} is not in config tcrs.")

    outdir = tcr_output_dir(config_path, tcr)
    prepdir = outdir / "prepared"
    prepdir.mkdir(parents=True, exist_ok=True)

    psf = path_for(cfg, config_path, "psf", tcr)
    dcd = path_for(cfg, config_path, "dcd", tcr)
    for key in [
        "psf","dcd","complex_reference_pdb","solvated_prmtop","complex_prmtop",
        "receptor_prmtop","ligand_prmtop"
    ]:
        p = path_for(cfg, config_path, key, tcr)
        if not p.is_file():
            raise FileNotFoundError(f"Missing {key}: {p}")

    universe = mda.Universe(str(psf), str(dcd), in_memory=False)
    eligible, selected, raw_dt, actual_spacing, times = select_frame_plan(cfg, universe)

    cdr_file = cdr_path(cfg, config_path)
    cdr_df = pd.read_csv(cdr_file, dtype={"tcr": str})

    weight_table = load_weight_table(cfg, config_path, tcr)
    selected_weights = pair_selected_weights(cfg, selected, weight_table)
    selected_weights.to_csv(prepdir / "selected_frame_weights.csv", index=False)
    selected_weights[["beta_dv","step","dv_kcal_mol"]].to_csv(
        prepdir / "selected_weights.dat", sep=" ", header=False, index=False
    )

    interface_df, contact_df, interface_frames = discover_interface(
        cfg, universe, eligible, cdr_df, tcr
    )
    interface_df.to_csv(prepdir / "interface_residues_original_numbering.csv", index=False)
    contact_df.to_csv(prepdir / "persistent_contact_pairs.csv", index=False)

    residue_map, interface_mapped = map_interface_to_amber(
        cfg, config_path, tcr, interface_df
    )
    residue_map.to_csv(prepdir / "amber_residue_mapping.csv", index=False)
    interface_mapped.to_csv(prepdir / "interface_residues_amber_mapping.csv", index=False)

    mmgbsa_meta = write_inputs(cfg, selected_weights,  residue_map,  interface_mapped, prepdir)

    manifest = {
        "tcr": tcr,
        "psf": str(psf),
        "dcd": str(dcd),
        "n_dcd_frames": len(universe.trajectory),
        "raw_dcd_frame_spacing_ns": raw_dt,
        "requested_mmgbsa_spacing_ns": float(cfg["analysis"]["sample_every_ns"]),
        "actual_mmgbsa_spacing_ns": actual_spacing,
        "n_mmgbsa_frames": len(selected_weights),
        "n_interface_discovery_frames": len(interface_frames),
        "analysis_start_ns": float(cfg["analysis"]["start_ns"]),
        "analysis_stop_ns": cfg["analysis"].get("stop_ns"),
        "interface_cutoff_A": float(cfg["interface"]["contact_cutoff_A"]),
        "interface_minimum_occupancy_fraction": float(cfg["interface"]["minimum_occupancy_fraction"]),
        "n_interface_residues": len(interface_mapped),
        "n_persistent_contact_pairs": len(contact_df),
        "temperature_K": float(cfg["gamd"]["temperature_K"]),
        "weight_source": str(cfg["gamd"]["weight_source"]),
        "mmgbsa": mmgbsa_meta,
    }
    (prepdir / "preparation_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()

