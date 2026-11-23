#!/usr/bin/env python3
from __future__ import annotations

import os
from pathlib import Path
from typing import Any

import yaml

KB_KCAL_PER_MOL_K = 0.00198720425864083


def load_config(path: str | Path) -> tuple[dict[str, Any], Path]:
    config_path = Path(path).expanduser().resolve()
    with config_path.open() as handle:
        cfg = yaml.safe_load(handle)
    return cfg, config_path


def expand_path(value: str, config_path: Path, cfg: dict[str, Any], tcr: str) -> Path:
    mapping = {
        "trajectory_root": os.path.expandvars(os.path.expanduser(str(cfg["paths"]["trajectory_root"]))),
        "topology_root": os.path.expandvars(os.path.expanduser(str(cfg["paths"]["topology_root"]))),
        "tcr": str(tcr),
        "trial": str(cfg["trial"]["id"]),
    }
    rendered = str(value).format(**mapping)
    rendered = os.path.expandvars(os.path.expanduser(rendered))
    p = Path(rendered)
    if not p.is_absolute():
        p = config_path.parent / p
    return p.resolve()


def path_for(cfg: dict[str, Any], config_path: Path, key: str, tcr: str) -> Path:
    """Resolve an input path, honoring optional per-TCR overrides.

    Normal behavior:
        cfg["paths"][key]

    Optional override behavior:
        cfg["topology_overrides"][TCR][key]

    This lets an entire trial point to a different topology_root, while also
    supporting rare cases where one TCR needs its own exact topology files.
    """
    tcr_key = str(tcr).zfill(2)
    overrides = cfg.get("topology_overrides", {}) or {}
    tcr_overrides = overrides.get(tcr_key, overrides.get(str(tcr), {})) or {}

    if key in tcr_overrides and tcr_overrides[key] not in (None, ""):
        return expand_path(tcr_overrides[key], config_path, cfg, tcr)

    return expand_path(cfg["paths"][key], config_path, cfg, tcr)


def trial_output_dir(config_path: Path) -> Path:
    p = config_path.parent / "results"
    p.mkdir(parents=True, exist_ok=True)
    return p


def tcr_output_dir(config_path: Path, tcr: str) -> Path:
    p = trial_output_dir(config_path) / f"TCR_{tcr}"
    p.mkdir(parents=True, exist_ok=True)
    return p


def cdr_path(cfg: dict[str, Any], config_path: Path) -> Path:
    p = Path(os.path.expandvars(os.path.expanduser(str(cfg["interface"]["cdr_ranges_csv"]))))
    if not p.is_absolute():
        p = config_path.parent / p
    return p.resolve()


def frame_dt_ns(cfg: dict[str, Any]) -> float:
    return (
        float(cfg["trajectory"]["timestep_fs"])
        * int(cfg["trajectory"]["dcd_frequency_steps"])
        / 1_000_000.0
    )


def frame_step(cfg: dict[str, Any], frame_index: int) -> int:
    return (
        int(cfg["trajectory"]["first_frame_step"])
        + int(frame_index) * int(cfg["trajectory"]["dcd_frequency_steps"])
    )


def frame_time_ns(cfg: dict[str, Any], frame_index: int) -> float:
    return frame_step(cfg, frame_index) * float(cfg["trajectory"]["timestep_fs"]) / 1_000_000.0


def format_print_res(indices: list[int]) -> str:
    """Compress sorted 1-based Amber residue numbers into semicolon-separated ranges."""
    values = sorted(set(int(x) for x in indices))
    if not values:
        raise ValueError("Cannot make print_res from an empty residue list.")
    groups = []
    start = prev = values[0]
    for value in values[1:]:
        if value == prev + 1:
            prev = value
            continue
        groups.append(str(start) if start == prev else f"{start}-{prev}")
        start = prev = value
    groups.append(str(start) if start == prev else f"{start}-{prev}")
    return "; ".join(groups)
