#!/usr/bin/env python3
"""
build_amber_topologies_ante.py

Robust CHARMM/NAMD > CHAMBER topology builder for the TCR-pMHC MMGBSA

Strategy
--------
1. Read the ORIGINAL NAMD PSF.
2. Attach coordinates from frame 0 of the matching DCD.
3. Load the SAME CHARMM RTF/PRM/STR files used for the simulation.
4. Convert the COMPLETE PSF to one solvated CHAMBER prmtop.
5. Use AmberTools' standard `ante-MMPBSA.py` to strip that topology into:
      complex  = MHC A+B + TCR C+D + peptide E
      receptor = TCR C+D
      ligand   = pMHC A+B+E
6. Write a complex reference PDB directly from the original PSF/DCD atom order.
7. Validate atom counts and covalent bonds in all written prmtops.

This deliberately avoids custom ParmEd Structure/PSF slicing, which can lose
terminal H-N bonds (e.g. HT1/HT2/HT3) in some ParmEd versions.

Required config
---------------
Existing paths:
  paths.psf
  paths.dcd
  paths.solvated_prmtop
  paths.complex_prmtop
  paths.receptor_prmtop
  paths.ligand_prmtop
  paths.complex_reference_pdb

Segments:
  system.segments.mhc_alpha
  system.segments.mhc_beta
  system.segments.tcr_alpha
  system.segments.tcr_beta
  system.segments.peptide

CHARMM files:
  charmm:
    files:
      - "/path/to/par_all36m_prot.prm"
      - "/path/to/toppar_water_ions.str"
    gb_radii: "mbondi2"

Usage
-----
Pilot:
  python scripts/build_amber_topologies.py \
      --config trials/<trial_name>/config.yaml \
      --tcr 06

All:
  python scripts/build_amber_topologies.py \
      --config trials/<trial_name>/config.yaml \
      --all

Use --force to replace existing outputs.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import yaml

import MDAnalysis as mda
import parmed as pmd
from parmed.amber import ChamberParm, ConvertFromPSF
from parmed.charmm import CharmmParameterSet, CharmmPsfFile
from parmed.tools.changeradii import ChRad


TOPOLOGY_OUTPUT_KEYS = {
    "solvated_prmtop",
    "complex_prmtop",
    "receptor_prmtop",
    "ligand_prmtop",
    "complex_reference_pdb",
}


# Config/path helpers

def load_config(path: str | Path) -> tuple[dict[str, Any], Path]:
    config_path = Path(path).expanduser().resolve()
    with config_path.open() as handle:
        cfg = yaml.safe_load(handle)
    return cfg, config_path


def expand_template(
    value: str,
    *,
    cfg: dict[str, Any],
    config_path: Path,
    tcr: str,
) -> Path:
    mapping = {
        "trajectory_root": os.path.expandvars(
            os.path.expanduser(str(cfg["paths"]["trajectory_root"]))
        ),
        "topology_root": os.path.expandvars(
            os.path.expanduser(str(cfg["paths"]["topology_root"]))
        ),
        "tcr": str(tcr),
        "trial": str(cfg["trial"]["id"]),
    }

    rendered = str(value).format(**mapping)
    rendered = os.path.expandvars(os.path.expanduser(rendered))
    p = Path(rendered)
    if not p.is_absolute():
        p = config_path.parent / p
    return p.resolve()


def path_for(
    cfg: dict[str, Any],
    config_path: Path,
    key: str,
    tcr: str,
) -> Path:
    tcr_key = str(tcr).zfill(2)
    overrides = cfg.get("topology_overrides", {}) or {}
    tcr_overrides = overrides.get(tcr_key, overrides.get(str(tcr), {})) or {}

    if key in TOPOLOGY_OUTPUT_KEYS and tcr_overrides.get(key):
        return expand_template(
            tcr_overrides[key],
            cfg=cfg,
            config_path=config_path,
            tcr=tcr,
        )

    return expand_template(
        cfg["paths"][key],
        cfg=cfg,
        config_path=config_path,
        tcr=tcr,
    )


def expand_charmm_files(
    cfg: dict[str, Any],
    config_path: Path,
) -> list[Path]:
    entries = (cfg.get("charmm") or {}).get("files")
    if not entries:
        raise ValueError(
            "config.yaml needs charmm.files containing the exact RTF/PRM/STR "
            "files used by the NAMD system."
        )

    out: list[Path] = []
    for entry in entries:
        raw = os.path.expandvars(os.path.expanduser(str(entry)))
        p = Path(raw)
        if not p.is_absolute():
            p = config_path.parent / p

        hits = sorted(Path(x).resolve() for x in glob.glob(str(p)))
        if not hits:
            raise FileNotFoundError(
                f"CHARMM file/pattern matched nothing: {p}"
            )
        out.extend(hits)

    for p in out:
        if not p.is_file():
            raise FileNotFoundError(p)

    return out


# Topology helpers

def apply_gb_radii(parm: ChamberParm, radii_set: str) -> None:
    allowed = {"amber6", "bondi", "mbondi", "mbondi2", "mbondi3"}
    if radii_set not in allowed:
        raise ValueError(
            f"Unsupported gb_radii={radii_set!r}; choose {sorted(allowed)}"
        )

    if "RADIUS_SET" not in parm.flag_list:
        parm.add_flag("RADIUS_SET", "1a80", num_items=1)
    if "RADII" not in parm.flag_list:
        parm.add_flag("RADII", "5E16.8", num_items=len(parm.atoms))
    if "SCREEN" not in parm.flag_list:
        parm.add_flag("SCREEN", "5E16.8", num_items=len(parm.atoms))

    ChRad(parm, radii_set)

    for i, atom in enumerate(parm.atoms):
        parm.parm_data["RADII"][i] = atom.solvent_radius
        parm.parm_data["SCREEN"][i] = atom.screen


def normalize_charmm_water_names(parm: ChamberParm) -> None:
    for res in parm.residues:
        if res.name != "TIP3":
            continue
        res.name = "WAT"
        for atom in res:
            if atom.name == "OH2":
                atom.name = "O"
    parm.remake_parm()


def set_dcd_frame0_coordinates(
    psf: CharmmPsfFile,
    psf_path: Path,
    dcd_path: Path,
) -> tuple[int, list[float] | None, mda.Universe]:
    u = mda.Universe(str(psf_path), str(dcd_path), in_memory=False)
    u.trajectory[0]

    if len(u.atoms) != len(psf.atoms):
        raise ValueError(
            f"PSF/DCD atom mismatch: PSF={len(psf.atoms)} DCD={len(u.atoms)}"
        )

    psf.coordinates = np.asarray(u.atoms.positions, dtype=float).copy()

    box = None
    dims = u.trajectory.ts.dimensions
    if dims is not None:
        dims = np.asarray(dims, dtype=float)
        if len(dims) >= 6 and np.isfinite(dims[:6]).all() and np.all(dims[:3] > 0):
            box = dims[:6].tolist()
            psf.box = box

    return len(u.trajectory), box, u


def residue_segid(res) -> str:
    return str(getattr(res, "segid", "")).strip()


def compress_indices(values: list[int]) -> str:
    """Convert 1-based residue indices to Amber mask body: 1-5,8,10-14."""
    vals = sorted(set(int(x) for x in values))
    if not vals:
        raise ValueError("Cannot make an Amber mask from an empty residue list.")

    chunks = []
    start = prev = vals[0]

    for value in vals[1:]:
        if value == prev + 1:
            prev = value
            continue
        chunks.append(str(start) if start == prev else f"{start}-{prev}")
        start = prev = value

    chunks.append(str(start) if start == prev else f"{start}-{prev}")
    return ",".join(chunks)


def amber_residue_mask(indices: list[int]) -> str:
    return ":" + compress_indices(indices)


def orphan_hydrogens(struct) -> list[str]:
    problems = []
    for atom in struct.atoms:
        if atom.atomic_number == 1 and len(atom.bond_partners) == 0:
            res = atom.residue
            problems.append(
                f"idx={atom.idx} atom={atom.name} "
                f"res={res.name}{res.number} segid={getattr(res, 'segid', '')}"
            )
    return problems


def ensure_output(path: Path, force: bool) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if not force:
            raise FileExistsError(
                f"Output exists: {path}. Use --force to replace it."
            )
        path.unlink()


def run_ante(
    ante_exe: str,
    *,
    source: Path,
    output: Path,
    strip_mask: str,
) -> None:
    """
    Use AmberTools' standard topology preprocessor only for stripping.
    """
    cmd = [
        ante_exe,
        "-p", str(source),
        "-c", str(output),
        "-s", strip_mask,
    ]

    print("Running:", " ".join(cmd))
    result = subprocess.run(
        cmd,
        text=True,
        capture_output=True,
    )

    if result.stdout:
        print(result.stdout)
    if result.returncode != 0:
        if result.stderr:
            print(result.stderr)
        raise RuntimeError(
            f"ante-MMPBSA.py failed with code {result.returncode}"
        )


def validate_written_topology(path: Path, expected_atoms: int | None = None):
    parm = pmd.load_file(str(path))

    if expected_atoms is not None and len(parm.atoms) != expected_atoms:
        raise ValueError(
            f"{path.name}: expected {expected_atoms} atoms, got {len(parm.atoms)}"
        )

    orphans = orphan_hydrogens(parm)
    if orphans:
        preview = "\n".join("  " + x for x in orphans[:20])
        raise ValueError(
            f"{path.name} contains orphan hydrogens after ante-MMPBSA.py:\n"
            + preview
        )

    return parm


# Reference PDB

def write_complex_reference_pdb(
    universe: mda.Universe,
    biological_segids: list[str],
    output: Path,
    force: bool,
) -> int:
    ensure_output(output, force)

    selection = universe.select_atoms(
        "segid " + " ".join(biological_segids)
    )

    if len(selection) == 0:
        raise ValueError(
            f"Reference PDB selection empty for SEGIDs {biological_segids}"
        )

    # Selection preserves original atom order, matching the order retained by
    # stripping the solvated prmtop.
    selection.write(str(output))
    return len(selection)


# Main build

def build_one(
    cfg: dict[str, Any],
    config_path: Path,
    tcr: str,
    charmm_files: list[Path],
    ante_exe: str,
    force: bool,
) -> None:
    tcr = str(tcr).zfill(2)

    psf_path = path_for(cfg, config_path, "psf", tcr)
    dcd_path = path_for(cfg, config_path, "dcd", tcr)

    if not psf_path.is_file():
        raise FileNotFoundError(psf_path)
    if not dcd_path.is_file():
        raise FileNotFoundError(dcd_path)

    outputs = {
        key: path_for(cfg, config_path, key, tcr)
        for key in TOPOLOGY_OUTPUT_KEYS
    }

    print("\n" + "=" * 78)
    print(f"TCR {tcr}: BUILDING CHAMBER TOPOLOGIES WITH ante-MMPBSA.py")
    print("=" * 78)
    print(f"PSF: {psf_path}")
    print(f"DCD: {dcd_path}")

    for key, p in outputs.items():
        ensure_output(p, force)

    # Full NAMD/CHARMM system
    psf = CharmmPsfFile(str(psf_path))
    n_dcd_frames, box, universe = set_dcd_frame0_coordinates(
        psf, psf_path, dcd_path
    )

    params = CharmmParameterSet(*(str(p) for p in charmm_files))
    psf.load_parameters(params)

    original_orphans = orphan_hydrogens(psf)
    if original_orphans:
        preview = "\n".join("  " + x for x in original_orphans[:20])
        raise ValueError(
            "ORIGINAL PSF contains orphan hydrogens; this is a real topology "
            "problem and should be fixed before MM/GBSA:\n" + preview
        )

    solvated = ConvertFromPSF(
        psf,
        params,
        title=f"TCR {tcr} full NAMD CHARMM system converted to CHAMBER",
    )

    radii_set = str((cfg.get("charmm") or {}).get("gb_radii", "mbondi2"))
    apply_gb_radii(solvated, radii_set)
    normalize_charmm_water_names(solvated)
    solvated.write_parm(str(outputs["solvated_prmtop"]))

    # Determine Amber residue masks by ORIGINAL PSF SEGID
    seg = cfg["system"]["segments"]
    biological_segids = [
        str(seg["mhc_alpha"]),
        str(seg["mhc_beta"]),
        str(seg["tcr_alpha"]),
        str(seg["tcr_beta"]),
        str(seg["peptide"]),
    ]
    receptor_segids = {
        str(seg["tcr_alpha"]),
        str(seg["tcr_beta"]),
    }
    ligand_segids = {
        str(seg["mhc_alpha"]),
        str(seg["mhc_beta"]),
        str(seg["peptide"]),
    }

    full_res_records = []
    for full_idx, res in enumerate(solvated.residues, start=1):
        full_res_records.append({
            "full_index": full_idx,
            "segid": residue_segid(res),
            "name": res.name,
            "number": res.number,
        })

    biological_full = [
        r["full_index"]
        for r in full_res_records
        if r["segid"] in set(biological_segids)
    ]
    nonbiological_full = [
        r["full_index"]
        for r in full_res_records
        if r["segid"] not in set(biological_segids)
    ]

    if not biological_full:
        raise ValueError(
            "No biological residues found by configured SEGIDs. "
            f"Configured={biological_segids}"
        )

    # Full -> complex residue-index map after stripping all non-biological res.
    biological_records = [
        r for r in full_res_records
        if r["segid"] in set(biological_segids)
    ]

    receptor_complex = [
        i
        for i, r in enumerate(biological_records, start=1)
        if r["segid"] in receptor_segids
    ]
    ligand_complex = [
        i
        for i, r in enumerate(biological_records, start=1)
        if r["segid"] in ligand_segids
    ]

    if len(receptor_complex) + len(ligand_complex) != len(biological_records):
        raise ValueError(
            "Receptor + ligand residue sets do not reconstruct the full complex."
        )

    # Use ante-MMPBSA.py for safe stripping
    if nonbiological_full:
        strip_nonbio = amber_residue_mask(nonbiological_full)
        run_ante(
            ante_exe,
            source=outputs["solvated_prmtop"],
            output=outputs["complex_prmtop"],
            strip_mask=strip_nonbio,
        )
    else:
        shutil.copy2(
            outputs["solvated_prmtop"],
            outputs["complex_prmtop"],
        )

    # receptor = complex minus pMHC
    run_ante(
        ante_exe,
        source=outputs["complex_prmtop"],
        output=outputs["receptor_prmtop"],
        strip_mask=amber_residue_mask(ligand_complex),
    )

    # ligand = complex minus TCR
    run_ante(
        ante_exe,
        source=outputs["complex_prmtop"],
        output=outputs["ligand_prmtop"],
        strip_mask=amber_residue_mask(receptor_complex),
    )

    # Reference PDB from exact DCD frame 0 + PSF order
    n_reference_atoms = write_complex_reference_pdb(
        universe,
        biological_segids,
        outputs["complex_reference_pdb"],
        force=True,  # already checked above
    )

    # Validate files
    solvated_check = validate_written_topology(
        outputs["solvated_prmtop"],
        expected_atoms=len(solvated.atoms),
    )
    complex_check = validate_written_topology(
        outputs["complex_prmtop"],
        expected_atoms=n_reference_atoms,
    )
    receptor_check = validate_written_topology(
        outputs["receptor_prmtop"],
    )
    ligand_check = validate_written_topology(
        outputs["ligand_prmtop"],
    )

    if len(receptor_check.atoms) + len(ligand_check.atoms) != len(complex_check.atoms):
        raise ValueError(
            "Written receptor + ligand atom counts do not reconstruct complex."
        )

    # Make sure radii survived ante stripping.
    for label, parm in [
        ("complex", complex_check),
        ("receptor", receptor_check),
        ("ligand", ligand_check),
    ]:
        if "RADII" not in parm.parm_data or len(parm.parm_data["RADII"]) != len(parm.atoms):
            raise ValueError(f"{label}: RADII missing after topology preparation")
        if "SCREEN" not in parm.parm_data or len(parm.parm_data["SCREEN"]) != len(parm.atoms):
            raise ValueError(f"{label}: SCREEN missing after topology preparation")

    manifest = {
        "tcr": tcr,
        "method": "full PSF -> CHAMBER; ante-MMPBSA.py stripping",
        "psf": str(psf_path),
        "dcd": str(dcd_path),
        "n_dcd_frames_seen": int(n_dcd_frames),
        "box_from_frame0": box,
        "charmm_files": [str(x) for x in charmm_files],
        "gb_radii": radii_set,
        "segments": {
            "complex": biological_segids,
            "receptor_TCR": sorted(receptor_segids),
            "ligand_pMHC": sorted(ligand_segids),
        },
        "residue_masks": {
            "strip_nonbiological_from_solvated": (
                amber_residue_mask(nonbiological_full)
                if nonbiological_full else None
            ),
            "strip_ligand_from_complex_to_make_receptor": amber_residue_mask(
                ligand_complex
            ),
            "strip_receptor_from_complex_to_make_ligand": amber_residue_mask(
                receptor_complex
            ),
        },
        "atom_counts": {
            "solvated": len(solvated_check.atoms),
            "complex": len(complex_check.atoms),
            "receptor": len(receptor_check.atoms),
            "ligand": len(ligand_check.atoms),
        },
        "outputs": {k: str(v) for k, v in outputs.items()},
    }

    manifest_path = outputs["complex_prmtop"].parent / "topology_manifest.json"
    if manifest_path.exists() and not force:
        raise FileExistsError(manifest_path)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    print("\nPASS")
    print(f"  solvated atoms : {len(solvated_check.atoms)}")
    print(f"  complex atoms  : {len(complex_check.atoms)}")
    print(f"  receptor atoms : {len(receptor_check.atoms)}")
    print(f"  ligand atoms   : {len(ligand_check.atoms)}")
    print(f"  manifest       : {manifest_path}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)

    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--tcr")
    group.add_argument("--all", action="store_true")

    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg, config_path = load_config(args.config)

    ante_exe = shutil.which("ante-MMPBSA.py")
    if ante_exe is None:
        raise SystemExit(
            "ante-MMPBSA.py is not on PATH. Activate the AmberTools environment "
            "before running this script."
        )

    charmm_files = expand_charmm_files(cfg, config_path)

    print(f"ante-MMPBSA.py: {ante_exe}")
    print("CHARMM files:")
    for p in charmm_files:
        print(f"  {p}")

    tcrs = (
        [str(x).zfill(2) for x in cfg["tcrs"]]
        if args.all
        else [str(args.tcr).zfill(2)]
    )

    failures = []
    for tcr in tcrs:
        try:
            build_one(
                cfg,
                config_path,
                tcr,
                charmm_files,
                ante_exe,
                args.force,
            )
        except Exception as exc:
            failures.append((tcr, exc))
            print(
                f"\nFAILED TCR {tcr}: "
                f"{type(exc).__name__}: {exc}"
            )
            if not args.all:
                raise

    if failures:
        print("\nFailures:")
        for tcr, exc in failures:
            print(f"  {tcr}: {type(exc).__name__}: {exc}")
        raise SystemExit(2)

    print("\nAll requested topology builds completed successfully.")


if __name__ == "__main__":
    main()
