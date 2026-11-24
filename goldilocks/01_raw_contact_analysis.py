#!/usr/bin/env python3
"""
Heavy-atom contact-feature analysis.

This is a standalone version of the original raw-contact analysis.

INPUT
-----
A directory called:

    TCR_heavy_contact/

containing exactly:

    6_1_contact_AB.dat
    7_1_contact_AB.dat
    8_1_contact_AB.dat
    9_1_contact_AB.dat
    10_1_contact_AB.dat
    11_1_contact_AB.dat
    12_1_contact_AB.dat
    13_1_contact_AB.dat
    14_1_contact_AB.dat
    15_1_contact_AB.dat
    16_1_contact_AB.dat


Expected contact-file lines look like:

    C 388 18 TRP - A 54 79 PHE - 26.3 % (1052 frame(s))

Interpretation:
    C/D = TCR
    A/B = MHC
    E   = peptide

Original segment mapping:
    C -> CP1 = TCR alpha
    D -> DP1 = TCR beta
    A -> AP1 = MHC
    B -> BP1 = MHC
    E -> EP1 = peptide


WORKFLOW
--------
heavy-atom .dat files
        ->
retained_contacts_by_tcr.csv
        ->
raw_contact_features.csv
        ->
original statistical analysis
        ->
original top-feature plot
        ->
original exploratory LOO logistic analysis


IMPORTANT
---------
The downstream feature definitions, statistics, thresholds, and plot
formation are retained from the original supplied script.

Only the input stage has been adapted so that the analysis can start
directly from the existing heavy-atom contact .dat files.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scipy.stats import spearmanr, mannwhitneyu, kruskal

from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score, balanced_accuracy_score


# =============================================================================
# PATHS
# =============================================================================

HERE = Path(__file__).resolve().parent

# Directory containing:
# 6_1_contact_AB.dat ... 16_1_contact_AB.dat
CONTACT_DIR = HERE / "TCR_ca_contact"

# Intermediate table expected by the original analysis
CONTACTS = HERE / "retained_contacts_by_tcr.csv"

# Output folders
RES = HERE / "results"
FIG = HERE / "figures"

for d in (RES, FIG):
    d.mkdir(parents=True, exist_ok=True)


# =============================================================================
# TCR LIST
# =============================================================================

TCR_IDS = list(range(6, 17))


# =============================================================================
# EFFICACY LABELS
#
# These replace interface_eda_config.json.
#
# none = ineffective
# *    = mixed/intermediate
# **   = effective
# =============================================================================

EFFICACY_GROUP = {
    6:  "**",
    7:  "none",
    8:  "none",
    9:  "**",
    10: "none",
    11: "*",
    12: "**",
    13: "**",
    14: "*",
    15: "*",
    16: "*",
}

# Binary classification:
# effective (**) = 1
# everything else = 0
BIN = {
    tcr: int(group == "**")
    for tcr, group in EFFICACY_GROUP.items()
}

# Ordinal classification used in the original plots/statistics:
# none = 0
# *    = 1
# **   = 2
ORD = {
    tcr: {
        "none": 0,
        "*": 1,
        "**": 2
    }[group]
    for tcr, group in EFFICACY_GROUP.items()
}


# =============================================================================
# ORIGINAL SEGMENT DEFINITIONS
# =============================================================================

CHAIN_TO_SEGMENT = {
    "A": "AP1",
    "B": "BP1",
    "C": "CP1",
    "D": "DP1",
    "E": "EP1",
}

TCR_CHAINS = {"C", "D"}
PMHC_CHAINS = {"A", "B", "E"}

MHC = {"AP1", "BP1"}
PEP = "EP1"

TCRA = "CP1"
TCRB = "DP1"


# =============================================================================
# ORIGINAL ANALYSIS SETTINGS
# =============================================================================

RNG = np.random.default_rng(0)

# Matches the efficacy colours used by the .Rmd notebooks and script 03:
# effective blue, intermediate grey, ineffective red.
CLASS_COLOR = {
    0: "#E41A1C",
    1: "#999999",
    2: "#377EB8"
}

# Retained/persistent contact threshold
OCC = 0.25

# Stable-contact threshold
STABLE = 0.50


# =============================================================================
# CONTACT-FILE PARSER
# =============================================================================

# Example line:
#
# C 388 18 TRP - A 54 79 PHE - 26.3 % (1052 frame(s))
#
# Captured fields:
#
# 1  = first chain
# 2  = first VMD residue index
# 3  = first residue ID
# 4  = first residue name
# 5  = second chain
# 6  = second VMD residue index
# 7  = second residue ID
# 8  = second residue name
# 9  = occupancy percentage
# 10 = number of frames containing the contact

CONTACT_PATTERN = re.compile(
    r"^\s*"
    r"([A-Za-z0-9]+)\s+"
    r"(-?\d+)\s+"
    r"(-?\d+)\s+"
    r"([A-Za-z0-9]+)\s+"
    r"-\s+"
    r"([A-Za-z0-9]+)\s+"
    r"(-?\d+)\s+"
    r"(-?\d+)\s+"
    r"([A-Za-z0-9]+)\s+"
    r"-\s+"
    r"([0-9]*\.?[0-9]+)\s*%\s*"
    r"\(\s*(\d+)\s+frame\(s\)\s*\)"
)


def parse_contact_file(path: Path, tcr: int):
    """
    Parse one heavy-atom contact .dat file.

    Only TCR <-> pMHC interactions are retained:

        C/D <-> A/B/E

    Contacts are always reoriented so that:
        TCR residue = first partner
        pMHC residue = second partner

    Occupancy is converted from percentage to a fraction:
        26.3% -> 0.263

    The second numerical residue field is used as the biological residue ID.
    The first numerical field is retained only as an audit column.
    """

    rows = []

    with path.open("r", errors="replace") as fh:

        for line_number, line in enumerate(fh, start=1):

            match = CONTACT_PATTERN.match(line)

            # Ignore headers, comments, blank lines, etc.
            if match is None:
                continue

            (
                chain1,
                residue_index1,
                resid1,
                resname1,
                chain2,
                residue_index2,
                resid2,
                resname2,
                occupancy_percent,
                frames_present,
            ) = match.groups()

            chain1 = chain1.upper()
            chain2 = chain2.upper()

            # ---------------------------------------------------------
            # Case 1:
            # first residue is TCR, second is pMHC
            # ---------------------------------------------------------

            if (
                chain1 in TCR_CHAINS
                and chain2 in PMHC_CHAINS
            ):

                tcr_chain = chain1
                tcr_residue_index = int(residue_index1)
                tcr_resid = int(resid1)
                tcr_resname = resname1

                partner_chain = chain2
                partner_residue_index = int(residue_index2)
                partner_resid = int(resid2)
                partner_resname = resname2

            # ---------------------------------------------------------
            # Case 2:
            # second residue is TCR, first is pMHC
            #
            # Reorient it into TCR -> pMHC order.
            # ---------------------------------------------------------

            elif (
                chain2 in TCR_CHAINS
                and chain1 in PMHC_CHAINS
            ):

                tcr_chain = chain2
                tcr_residue_index = int(residue_index2)
                tcr_resid = int(resid2)
                tcr_resname = resname2

                partner_chain = chain1
                partner_residue_index = int(residue_index1)
                partner_resid = int(resid1)
                partner_resname = resname1

            # ---------------------------------------------------------
            # Ignore anything that isn't TCR <-> pMHC.
            # ---------------------------------------------------------

            else:
                continue

            occupancy = float(occupancy_percent) / 100.0

            rows.append({
                # -----------------------------------------------------
                # Columns required by the original analysis
                # -----------------------------------------------------

                "tcr": int(tcr),

                "tcr_segment":
                    CHAIN_TO_SEGMENT[tcr_chain],

                "tcr_resid":
                    tcr_resid,

                "partner_segment":
                    CHAIN_TO_SEGMENT[partner_chain],

                "partner_resid":
                    partner_resid,

                "occupancy":
                    occupancy,

                # -----------------------------------------------------
                # Extra audit columns.
                #
                # These are NOT used by build_features().
                # -----------------------------------------------------

                "tcr_chain":
                    tcr_chain,

                "tcr_resname":
                    tcr_resname,

                "tcr_residue_index":
                    tcr_residue_index,

                "partner_chain":
                    partner_chain,

                "partner_resname":
                    partner_resname,

                "partner_residue_index":
                    partner_residue_index,

                "frames_present":
                    int(frames_present),

                "source_file":
                    path.name,

                "source_line":
                    line_number,
            })

    return rows


# =============================================================================
# BUILD retained_contacts_by_tcr.csv
# =============================================================================

def build_contact_table():
    """
    Read the 11 explicitly named heavy-atom contact files and build the
    retained_contacts_by_tcr.csv table expected by the original analysis.
    """

    print("=" * 70)
    print(
        "BUILDING retained_contacts_by_tcr.csv "
        "FROM HEAVY-ATOM CONTACT FILES"
    )
    print("=" * 70)

    if not CONTACT_DIR.exists():

        raise FileNotFoundError(
            f"\nContact directory does not exist:\n"
            f"{CONTACT_DIR}\n"
        )

    all_rows = []

    # -----------------------------------------------------------------
    # Explicit filenames.
    #
    # No filename inference is performed.
    # -----------------------------------------------------------------

    for tcr in TCR_IDS:

        path = (
            CONTACT_DIR
            / f"{tcr}_1_contact_AB.dat"
        )

        if not path.exists():

            raise FileNotFoundError(
                f"\nMissing contact file for TCR {tcr}:\n"
                f"{path}\n"
            )

        print()
        print(f"TCR {tcr}")
        print(f"  Reading: {path.name}")

        parsed = parse_contact_file(
            path=path,
            tcr=tcr
        )

        if len(parsed) == 0:

            raise RuntimeError(
                f"\nTCR {tcr}: the file exists, but no "
                f"C/D <-> A/B/E contact lines could be parsed:\n"
                f"{path}\n"
            )

        print(
            f"  Parsed TCR-pMHC residue contacts: "
            f"{len(parsed)}"
        )

        all_rows.extend(parsed)

    # -----------------------------------------------------------------
    # Combine all TCRs
    # -----------------------------------------------------------------

    df = pd.DataFrame(all_rows)

    if df.empty:

        raise RuntimeError(
            "No contacts were parsed from any input file."
        )

    # These fields uniquely define one TCR-pMHC residue pair
    pair_cols = [
        "tcr",
        "tcr_segment",
        "tcr_resid",
        "partner_segment",
        "partner_resid",
    ]

    # -----------------------------------------------------------------
    # Remove only exact duplicate records.
    #
    # This protects against accidentally duplicated lines without
    # changing the scientific contact definition.
    # -----------------------------------------------------------------

    before = len(df)

    df = (
        df
        .drop_duplicates(
            subset=pair_cols + ["occupancy"]
        )
        .copy()
    )

    exact_duplicates_removed = (
        before - len(df)
    )

    # -----------------------------------------------------------------
    # Check whether one residue pair has conflicting occupancy values.
    #
    # We stop rather than silently choosing one.
    # -----------------------------------------------------------------

    conflicting = (
        df
        .groupby(pair_cols)["occupancy"]
        .nunique()
        .reset_index(name="n_occupancies")
    )

    conflicting = conflicting[
        conflicting["n_occupancies"] > 1
    ]

    if not conflicting.empty:

        print()
        print(
            "ERROR: identical residue pairs were found "
            "with different occupancies:"
        )

        print(
            conflicting
            .head(20)
            .to_string(index=False)
        )

        raise RuntimeError(
            "Conflicting occupancy values detected for "
            "the same TCR-pMHC residue pair."
        )

    # -----------------------------------------------------------------
    # Sort deterministically
    # -----------------------------------------------------------------

    df = (
        df
        .sort_values(pair_cols)
        .reset_index(drop=True)
    )

    # -----------------------------------------------------------------
    # Save intermediate contact table
    # -----------------------------------------------------------------

    df.to_csv(
        CONTACTS,
        index=False
    )

    print()
    print("Contact conversion complete.")
    print(
        f"  Exact duplicate rows removed: "
        f"{exact_duplicates_removed}"
    )
    print(
        f"  Total contact rows: "
        f"{len(df)}"
    )
    print(
        f"  Saved: "
        f"{CONTACTS}"
    )

    print()
    print("Detected TCR-pMHC residue pairs per TCR:")

    counts = (
        df
        .groupby("tcr")
        .size()
        .rename("detected_contacts")
    )

    print(
        counts.to_string()
    )

    return df


# =============================================================================
# ORIGINAL FEATURE CONSTRUCTION
# =============================================================================

def build_features():

    df = pd.read_csv(CONTACTS)

    rows = []

    for tcr, g in df.groupby("tcr"):

        # Any detected contact
        det = g[
            g["occupancy"] > 0
        ]

        # Persistent / retained contact
        ret = g[
            g["occupancy"] >= OCC
        ]

        # TCR-peptide persistent contacts
        pep = ret[
            ret["partner_segment"] == PEP
        ]

        # TCR-MHC persistent contacts
        mhc = ret[
            ret["partner_segment"].isin(MHC)
        ]

        row = {

            "tcr":
                int(tcr),

            "bin":
                BIN[int(tcr)],

            "ord":
                ORD[int(tcr)],

            # =========================================================
            # Interface size
            # (# persistent residue-residue contacts)
            # =========================================================

            "n_contacts_total":
                len(ret),

            "n_tcr_pep":
                len(pep),

            "n_tcr_mhc":
                len(mhc),

            "n_alpha_pep":
                len(
                    pep[
                        pep["tcr_segment"] == TCRA
                    ]
                ),

            "n_beta_pep":
                len(
                    pep[
                        pep["tcr_segment"] == TCRB
                    ]
                ),

            # =========================================================
            # Contact strength
            #
            # Sum of occupancy approximately represents the expected
            # number of persistent contacts present per frame.
            # =========================================================

            "sum_occ_total":
                ret["occupancy"].sum(),

            "sum_occ_tcr_pep":
                pep["occupancy"].sum(),

            # =========================================================
            # Stability / persistence
            # =========================================================

            "mean_occ_detected":
                det["occupancy"].mean(),

            "mean_occ_retained":
                ret["occupancy"].mean(),

            "frac_stable":
                (
                    det["occupancy"]
                    >= STABLE
                ).mean(),

            "max_occ_tcr_pep":
                (
                    pep["occupancy"].max()
                    if len(pep)
                    else 0.0
                ),

            # =========================================================
            # Number of distinct TCR residues engaged
            # =========================================================

            "n_tcr_resid_engaged":
                (
                    ret[
                        [
                            "tcr_segment",
                            "tcr_resid"
                        ]
                    ]
                    .drop_duplicates()
                    .shape[0]
                ),
        }

        rows.append(row)

    feat = (
        pd.DataFrame(rows)
        .sort_values("tcr")
        .reset_index(drop=True)
    )

    feat.to_csv(
        RES / "raw_contact_features.csv",
        index=False
    )

    return feat


# =============================================================================
# ORIGINAL BENJAMINI-HOCHBERG CORRECTION
# =============================================================================

def bh(p):

    p = np.asarray(
        p,
        float
    )

    n = len(p)

    o = np.argsort(p)

    r = (
        p[o]
        * n
        / (
            np.arange(n)
            + 1
        )
    )

    r = (
        np.minimum.accumulate(
            r[::-1]
        )[::-1]
    )

    out = np.empty(n)

    out[o] = np.clip(
        r,
        0,
        1
    )

    return out


# =============================================================================
# ORIGINAL COHEN'S d
# =============================================================================

def shared_separation(x, yb):
    """
    How separated are effective vs non-effective, in pooled-SD units
    (Cohen's d).

    A shared feature that distinguishes effective TCRs shows a large
    absolute d and relatively tight effective spread.
    """

    a = x[
        yb == 1
    ]

    b = x[
        yb == 0
    ]

    sp = (
        np.sqrt(
            (
                (len(a) - 1)
                * a.var(ddof=1)
                +
                (len(b) - 1)
                * b.var(ddof=1)
            )
            /
            (
                len(a)
                + len(b)
                - 2
            )
        )
        if (
            len(a) > 1
            and len(b) > 1
        )
        else np.nan
    )

    return (
        (a.mean() - b.mean())
        / sp
        if sp and sp > 0
        else np.nan
    )


# =============================================================================
# ORIGINAL FEATURE STATISTICS
# =============================================================================

def analyse(feat):

    cols = [
        c
        for c in feat.columns
        if c not in {
            "tcr",
            "bin",
            "ord"
        }
    ]

    yb = feat[
        "bin"
    ].values

    yo = feat[
        "ord"
    ].values

    rows = []

    for c in cols:

        x = (
            feat[c]
            .values
            .astype(float)
        )

        # -------------------------------------------------------------
        # Binary AUROC
        # -------------------------------------------------------------

        auc = roc_auc_score(
            yb,
            x
        )

        # -------------------------------------------------------------
        # Mann-Whitney:
        # effective vs non-effective
        # -------------------------------------------------------------

        _, pmw = mannwhitneyu(
            x[yb == 1],
            x[yb == 0],
            alternative="two-sided"
        )

        # -------------------------------------------------------------
        # Spearman:
        # relationship with ordinal efficacy
        # -------------------------------------------------------------

        rho, prho = spearmanr(
            x,
            yo
        )

        # -------------------------------------------------------------
        # Kruskal-Wallis:
        # none vs * vs **
        # -------------------------------------------------------------

        try:

            _, pk = kruskal(
                x[yo == 0],
                x[yo == 1],
                x[yo == 2]
            )

        except ValueError:

            pk = np.nan

        # -------------------------------------------------------------
        # Class means
        # -------------------------------------------------------------

        m0 = x[
            yo == 0
        ].mean()

        m1 = x[
            yo == 1
        ].mean()

        m2 = x[
            yo == 2
        ].mean()

        # -------------------------------------------------------------
        # Original "effective between extremes" descriptor
        # -------------------------------------------------------------

        eff_between = bool(
            min(m0, m1)
            <= m2
            <= max(m0, m1)
        )

        rows.append({

            "feature":
                c,

            "binary_auroc_oriented":
                max(
                    auc,
                    1 - auc
                ),

            "cohens_d_eff_vs_rest":
                shared_separation(
                    x,
                    yb
                ),

            "mannwhitney_p":
                pmw,

            "spearman_rho":
                rho,

            "kruskal_p":
                pk,

            "eff_between_extremes":
                eff_between,

            "mean_none":
                m0,

            "mean_star":
                m1,

            "mean_starstar":
                m2,
        })

    out = pd.DataFrame(
        rows
    )

    out[
        "mannwhitney_p_BH"
    ] = bh(
        out[
            "mannwhitney_p"
        ].values
    )

    out[
        "kruskal_p_BH"
    ] = bh(
        out[
            "kruskal_p"
        ]
        .fillna(1)
        .values
    )

    out[
        "abs_d"
    ] = (
        out[
            "cohens_d_eff_vs_rest"
        ]
        .abs()
    )

    out = (
        out
        .sort_values(
            "abs_d",
            ascending=False
        )
        .reset_index(drop=True)
    )

    out.to_csv(
        RES / "raw_contact_stats.csv",
        index=False
    )

    return out, cols


# =============================================================================
# ORIGINAL EXPLORATORY LOO LOGISTIC
# =============================================================================

def logo_loo(feat, feats):
    """
    Leave-one-TCR-out logistic regression on the supplied feature(s).

    This function is retained from the original first script.

    Note:
    The feature ranking used to choose best1/best2 is performed before
    this function using all TCRs. Therefore this particular output should
    be treated as exploratory rather than as the leakage-safe Goldilocks
    validation performed by the second script.
    """

    X = (
        feat[
            feats
        ]
        .values
        .astype(float)
    )

    yb = (
        feat[
            "bin"
        ]
        .values
        .astype(int)
    )

    def cv(y):

        loo = LeaveOneOut()

        s = np.zeros(
            len(y)
        )

        for tr, te in loo.split(X):

            sc = StandardScaler().fit(
                X[tr]
            )

            m = LogisticRegression(
                max_iter=5000,
                class_weight="balanced"
            )

            m.fit(
                sc.transform(
                    X[tr]
                ),
                y[tr]
            )

            if 1 in m.classes_:

                class_index = (
                    list(
                        m.classes_
                    )
                    .index(1)
                )

                s[te] = (
                    m.predict_proba(
                        sc.transform(
                            X[te]
                        )
                    )[
                        0,
                        class_index
                    ]
                )

            else:

                s[te] = 0.0

        return (
            roc_auc_score(
                y,
                s
            )
            if len(set(y)) > 1
            else np.nan
        )

    obs = cv(
        yb
    )

    null = np.array([
        cv(
            RNG.permutation(
                yb
            )
        )
        for _ in range(2000)
    ])

    null = null[
        ~np.isnan(null)
    ]

    p = (
        np.sum(
            null >= obs
        )
        + 1
    ) / (
        len(null)
        + 1
    )

    return {

        "features":
            feats,

        "loo_auroc":
            float(obs),

        "null_mean":
            float(
                null.mean()
            ),

        "null_95pct":
            float(
                np.percentile(
                    null,
                    95
                )
            ),

        "p_value":
            float(p),
    }


# =============================================================================
# ORIGINAL TOP-FEATURE PLOT
# =============================================================================

def plot_top(
    feat,
    stats,
    k=6
):

    top = (
        stats
        .head(k)[
            "feature"
        ]
        .tolist()
    )

    fig, axes = plt.subplots(
        2,
        3,
        figsize=(15, 8)
    )

    yo = (
        feat[
            "ord"
        ]
        .values
    )

    for ax, c in zip(
        axes.ravel(),
        top
    ):

        for cl in (
            0,
            1,
            2
        ):

            xv = (
                feat.loc[
                    yo == cl,
                    c
                ]
                .values
            )

            jit = (
                cl
                +
                (
                    RNG.random(
                        len(xv)
                    )
                    - 0.5
                )
                * 0.22
            )

            ax.scatter(
                jit,
                xv,
                color=CLASS_COLOR[cl],
                edgecolor="k",
                s=70,
                zorder=3
            )

            ax.hlines(
                xv.mean(),
                cl - 0.3,
                cl + 0.3,
                color="k",
                lw=2
            )

        d = (
            stats.loc[
                stats["feature"] == c,
                "cohens_d_eff_vs_rest"
            ]
            .values[0]
        )

        auc = (
            stats.loc[
                stats["feature"] == c,
                "binary_auroc_oriented"
            ]
            .values[0]
        )

        ax.set_xticks(
            [0, 1, 2]
        )

        ax.set_xticklabels(
            [
                "none",
                "*",
                "**"
            ],
            fontsize=9
        )

        ax.set_title(
            f"{c}\n"
            f"AUROC={auc:.2f}  "
            f"d={d:+.2f}",
            fontsize=9
        )

        ax.grid(
            alpha=0.25
        )

    fig.suptitle(
        "Raw GaMD interface contact features by class "
        "(black bar = class mean)",
        fontsize=12
    )

    fig.tight_layout(
        rect=[
            0,
            0,
            1,
            0.96
        ]
    )

    fig.savefig(
        FIG
        / "raw_contact_top_features.png",
        dpi=200
    )

    plt.close(
        fig
    )


# =============================================================================
# MAIN
# =============================================================================

def main():

    print("=" * 70)
    print("HEAVY-ATOM CONTACT-FEATURE TEST")
    print("=" * 70)

    # -----------------------------------------------------------------
    # STEP 1
    # Adapt the existing .dat files into the original contact-table format
    # -----------------------------------------------------------------

    build_contact_table()

    # -----------------------------------------------------------------
    # STEP 2
    # Original per-TCR feature construction
    # -----------------------------------------------------------------

    feat = build_features()

    print()
    print(
        f"TCRs={len(feat)}  "
        f"effective={int(feat['bin'].sum())}"
    )
    print()

    print(
        feat.to_string(
            index=False
        )
    )

    # -----------------------------------------------------------------
    # STEP 3
    # Original statistical analysis
    # -----------------------------------------------------------------

    stats, cols = analyse(
        feat
    )

    print()
    print(
        "Feature ranking by effect size "
        "(Cohen's d, effective vs rest):"
    )

    print(
        "feature               "
        "AUROC  d      "
        "MW_p  MW_BH  "
        "rho    KW_BH  "
        "eff_mid"
    )

    for _, r in stats.iterrows():

        print(
            f"  "
            f"{r['feature']:<20} "
            f"{r['binary_auroc_oriented']:.2f}  "
            f"{r['cohens_d_eff_vs_rest']:+.2f}  "
            f"{r['mannwhitney_p']:.2f}  "
            f"{r['mannwhitney_p_BH']:.2f}   "
            f"{r['spearman_rho']:+.2f}  "
            f"{r['kruskal_p_BH']:.2f}   "
            f"{r['eff_between_extremes']}"
        )

    # -----------------------------------------------------------------
    # STEP 4
    # Original plot
    # -----------------------------------------------------------------

    plot_top(
        feat,
        stats
    )

    # -----------------------------------------------------------------
    # STEP 5
    # Original exploratory feature-ranking + LOO test
    # -----------------------------------------------------------------

    best1 = [
        stats.iloc[0][
            "feature"
        ]
    ]

    best2 = (
        stats
        .head(2)[
            "feature"
        ]
        .tolist()
    )

    r1 = logo_loo(
        feat,
        best1
    )

    r2 = logo_loo(
        feat,
        best2
    )

    print()
    print(
        "Leave-one-TCR-out logistic "
        "(original exploratory generalizability test):"
    )

    print(
        f"  best feature {best1}: "
        f"AUROC={r1['loo_auroc']:.2f} "
        f"null={r1['null_mean']:.2f} "
        f"p={r1['p_value']:.3f}"
    )

    print(
        f"  top-2 {best2}: "
        f"AUROC={r2['loo_auroc']:.2f} "
        f"null={r2['null_mean']:.2f} "
        f"p={r2['p_value']:.3f}"
    )

    # -----------------------------------------------------------------
    # Save original LOO results
    # -----------------------------------------------------------------

    with open(
        RES / "raw_contact_logo.json",
        "w"
    ) as fh:

        json.dump(
            {
                "best1": r1,
                "best2": r2
            },
            fh,
            indent=2
        )

    # -----------------------------------------------------------------
    # Final output summary
    # -----------------------------------------------------------------

    print()
    print("=" * 70)
    print("ANALYSIS COMPLETE")
    print("=" * 70)

    print()
    print("Saved:")

    print(
        f"  {CONTACTS}"
    )

    print(
        f"  "
        f"{RES / 'raw_contact_features.csv'}"
    )

    print(
        f"  "
        f"{RES / 'raw_contact_stats.csv'}"
    )

    print(
        f"  "
        f"{FIG / 'raw_contact_top_features.png'}"
    )

    print(
        f"  "
        f"{RES / 'raw_contact_logo.json'}"
    )


if __name__ == "__main__":
    main()
