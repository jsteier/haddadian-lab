#!/usr/bin/env python3
"""
Plot the Goldilocks / optimal-interface-engagement signal.

INPUTS
------
results/raw_contact_features.csv
    Produced by 01_raw_contact_analysis.py

results/nested_logo.json
    Produced by 02_goldilocks_logo.py


OUTPUT
------
figures/goldilocks_engagement.png


METHOD
------
For visualization only:

1. Take the same five engagement features used in the Goldilocks
   validation script.

2. Standardize each feature across the complete cohort.

3. Average the five z-scores to create one descriptive
   "interface engagement" coordinate per TCR.

4. Define the cohort median engagement as the visualization center.

5. Plot each TCR at:
       x = engagement score
       y = efficacy class

6. Calculate descriptive in-sample AUROC for:
       a. linear engagement
       b. centrality = -abs(engagement - cohort median)

7. Read the leakage-safe leave-one-TCR-out centrality AUROC and
   permutation p-value directly from results/nested_logo.json.

IMPORTANT
---------
The globally standardized x-coordinate is for visualization.

The leakage-safe LOO statistic shown in the title comes from script 2,
where scaling and center estimation occur independently inside each
training fold.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score


# =============================================================================
# PATHS
# =============================================================================

HERE = Path(__file__).resolve().parent

RES = HERE / "results"
FIG = HERE / "figures"

FIG.mkdir(
    parents=True,
    exist_ok=True
)

FEATURE_FILE = (
    RES
    / "raw_contact_features.csv"
)

NESTED_FILE = (
    RES
    / "nested_logo.json"
)

OUTPUT_PLOT = (
    FIG
    / "goldilocks_engagement.png"
)


# =============================================================================
# SAME ENGAGEMENT FEATURES AS SCRIPT 2
# =============================================================================

ENGAGE = [
    "n_contacts_total",
    "sum_occ_total",
    "n_tcr_resid_engaged",
    "n_tcr_pep",
    "sum_occ_tcr_pep",
]


# =============================================================================
# CLASS DEFINITIONS
# =============================================================================

CLASS_LABEL = {
    0: "Ineffective",
    1: "Intermediate",
    2: "Effective",
}

# Matches the efficacy colours used by the .Rmd notebooks:
# effective blue, intermediate grey, ineffective red.
CLASS_COLOR = {
    0: "#E41A1C",
    1: "#999999",
    2: "#377EB8",
}


# =============================================================================
# LOAD INPUTS
# =============================================================================

def load_data():

    if not FEATURE_FILE.exists():

        raise FileNotFoundError(
            "\nCould not find:\n"
            f"{FEATURE_FILE}\n\n"
            "Run first:\n"
            "    python 01_raw_contact_analysis.py\n"
        )

    if not NESTED_FILE.exists():

        raise FileNotFoundError(
            "\nCould not find:\n"
            f"{NESTED_FILE}\n\n"
            "Run first:\n"
            "    python 02_goldilocks_logo.py\n"
        )

    feat = pd.read_csv(
        FEATURE_FILE
    )

    with open(
        NESTED_FILE,
        "r"
    ) as fh:

        nested = json.load(
            fh
        )

    return feat, nested


# =============================================================================
# BUILD DESCRIPTIVE ENGAGEMENT AXIS
# =============================================================================

def make_engagement_axis(feat):
    """
    Create the descriptive cohort-wide engagement axis shown in the plot.

    This is NOT used to obtain the leakage-safe LOO AUROC.

    It is simply the visualization coordinate corresponding to the
    same five features used in script 2.
    """

    missing = [
        c
        for c in ENGAGE
        if c not in feat.columns
    ]

    if missing:

        raise ValueError(
            "Missing engagement features from "
            "raw_contact_features.csv:\n"
            + "\n".join(missing)
        )

    X = (
        feat[
            ENGAGE
        ]
        .values
        .astype(float)
    )

    # -------------------------------------------------------------
    # Standardize each engagement feature over the complete cohort.
    #
    # This is for plotting/descriptive in-sample statistics only.
    # -------------------------------------------------------------

    scaler = StandardScaler()

    Z = scaler.fit_transform(
        X
    )

    # -------------------------------------------------------------
    # Mean z-score = integrated interface engagement
    # -------------------------------------------------------------

    engagement = Z.mean(
        axis=1
    )

    return engagement


# =============================================================================
# DESCRIPTIVE IN-SAMPLE STATISTICS
# =============================================================================

def descriptive_metrics(
    engagement,
    y_binary
):
    """
    Calculate the two in-sample statistics displayed in the example plot.

    linear:
        direct relationship between engagement and efficacy

    centrality:
        closeness to cohort median engagement
    """

    center = np.median(
        engagement
    )

    centrality = (
        -np.abs(
            engagement
            - center
        )
    )

    # -------------------------------------------------------------
    # Linear AUROC
    #
    # Orient it so that direction does not matter, matching the
    # oriented feature-AUROC convention from the original analysis.
    # -------------------------------------------------------------

    auc_linear_raw = roc_auc_score(
        y_binary,
        engagement
    )

    auc_linear = max(
        auc_linear_raw,
        1 - auc_linear_raw
    )

    # -------------------------------------------------------------
    # Centrality AUROC
    #
    # Higher value = closer to cohort center.
    # -------------------------------------------------------------

    auc_centrality = roc_auc_score(
        y_binary,
        centrality
    )

    return {
        "center":
            float(center),

        "centrality":
            centrality,

        "linear_auc":
            float(auc_linear),

        "centrality_auc":
            float(auc_centrality),
    }


# =============================================================================
# READ LEAKAGE-SAFE RESULT FROM SCRIPT 2
# =============================================================================

def get_loo_result(nested):
    """
    Read the primary median-centrality result produced by script 2.
    """

    key = (
        "engagement(5feat)"
        "|centrality"
        "|median"
    )

    if key not in nested:

        print(
            "\nAvailable nested_logo.json entries:"
        )

        for k in nested:

            print(
                f"  {k}"
            )

        raise KeyError(
            "\nCould not find the expected "
            "5-feature median-centrality result:\n"
            f"{key}"
        )

    result = nested[
        key
    ]

    return {
        "auroc":
            float(
                result["auroc"]
            ),

        "p_value":
            float(
                result["p_value"]
            ),

        "null_mean":
            float(
                result["null_mean"]
            ),

        "null_95pct":
            float(
                result["null_95pct"]
            ),
    }


# =============================================================================
# SAVE ENGAGEMENT VALUES
# =============================================================================

def save_engagement_table(
    feat,
    engagement,
    descriptive
):
    """
    Save the x-coordinate and centrality values used in the figure.
    """

    out = feat[
        [
            "tcr",
            "bin",
            "ord"
        ]
    ].copy()

    out[
        "interface_engagement"
    ] = engagement

    out[
        "centrality_to_cohort_median"
    ] = descriptive[
        "centrality"
    ]

    out[
        "distance_from_cohort_median"
    ] = np.abs(
        engagement
        - descriptive["center"]
    )

    out.to_csv(
        RES
        / "goldilocks_engagement_values.csv",
        index=False
    )

    return out


# =============================================================================
# PLOT
# =============================================================================

def make_plot(
    feat,
    engagement,
    descriptive,
    loo
):

    y_ord = (
        feat[
            "ord"
        ]
        .values
        .astype(int)
    )

    tcrs = (
        feat[
            "tcr"
        ]
        .values
        .astype(int)
    )

    center = descriptive[
        "center"
    ]

    # -------------------------------------------------------------
    # Figure
    # -------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(
            12,
            5.6
        )
    )

    # -------------------------------------------------------------
    # Plot TCRs by efficacy class
    # -------------------------------------------------------------

    for cl in (
        0,
        1,
        2
    ):

        mask = (
            y_ord == cl
        )

        ax.scatter(
            engagement[
                mask
            ],
            y_ord[
                mask
            ],
            s=105,
            color=CLASS_COLOR[
                cl
            ],
            edgecolor="black",
            linewidth=0.8,
            label=CLASS_LABEL[
                cl
            ],
            zorder=3
        )

    # -------------------------------------------------------------
    # Label each point with TCR number
    # -------------------------------------------------------------

    for x, y, tcr in zip(
        engagement,
        y_ord,
        tcrs
    ):

        ax.annotate(
            str(tcr),
            xy=(
                x,
                y
            ),
            xytext=(
                0,
                8
            ),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=9
        )

    # -------------------------------------------------------------
    # Cohort median / proposed optimum
    # -------------------------------------------------------------

    ax.axvline(
        center,
        color="0.3",
        linestyle="--",
        linewidth=1.4,
        label="cohort median (optimum?)",
        zorder=2
    )

    # -------------------------------------------------------------
    # Axes
    # -------------------------------------------------------------

    ax.set_yticks(
        [
            0,
            1,
            2
        ]
    )

    ax.set_yticklabels(
        [
            "Ineffective",
            "Intermediate",
            "Effective"
        ]
    )

    ax.set_ylim(
        -0.2,
        2.2
    )

    ax.set_xlabel(
        "Interface engagement "
        "(mean z-score of contact size + strength)",
        fontsize=11
    )

    # -------------------------------------------------------------
    # Title
    # -------------------------------------------------------------

    line1 = (
        "Goldilocks test: "
        "interface engagement by TCR efficacy"
    )

    line2 = (
        "in-sample AUROC  "
        f"linear={descriptive['linear_auc']:.2f}  "
        f"centrality={descriptive['centrality_auc']:.2f}"
        "  |  "
        "leakage-safe LOO centrality "
        f"AUROC={loo['auroc']:.2f} "
        f"(p={loo['p_value']:.2f})"
    )

    ax.set_title(
        line1
        + "\n"
        + line2,
        fontsize=12
    )

    # -------------------------------------------------------------
    # Styling
    # -------------------------------------------------------------

    ax.grid(
        alpha=0.25
    )

    ax.legend(
        loc="upper right",
        frameon=True,
        fontsize=9
    )

    fig.tight_layout()

    fig.savefig(
        OUTPUT_PLOT,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(
        fig
    )


# =============================================================================
# MAIN
# =============================================================================

def main():

    print(
        "=" * 72
    )

    print(
        "GOLDILOCKS INTERFACE-ENGAGEMENT PLOT"
    )

    print(
        "=" * 72
    )

    # -------------------------------------------------------------
    # Load outputs from scripts 1 and 2
    # -------------------------------------------------------------

    feat, nested = load_data()

    print(
        f"\nLoaded {len(feat)} TCRs "
        f"from {FEATURE_FILE}"
    )

    # -------------------------------------------------------------
    # Engagement coordinate
    # -------------------------------------------------------------

    engagement = (
        make_engagement_axis(
            feat
        )
    )

    # -------------------------------------------------------------
    # In-sample descriptive statistics
    # -------------------------------------------------------------

    y_binary = (
        feat[
            "bin"
        ]
        .values
        .astype(int)
    )

    descriptive = (
        descriptive_metrics(
            engagement,
            y_binary
        )
    )

    # -------------------------------------------------------------
    # Leakage-safe result from script 2
    # -------------------------------------------------------------

    loo = get_loo_result(
        nested
    )

    # -------------------------------------------------------------
    # Save numerical engagement coordinates
    # -------------------------------------------------------------

    values = (
        save_engagement_table(
            feat,
            engagement,
            descriptive
        )
    )

    # -------------------------------------------------------------
    # Print values
    # -------------------------------------------------------------

    print()
    print(
        "Interface engagement values:"
    )

    print(
        values
        .sort_values(
            "interface_engagement"
        )
        .to_string(
            index=False
        )
    )

    print()
    print(
        f"Cohort median engagement: "
        f"{descriptive['center']:.4f}"
    )

    print()
    print(
        "Descriptive in-sample statistics:"
    )

    print(
        f"  Linear AUROC:      "
        f"{descriptive['linear_auc']:.3f}"
    )

    print(
        f"  Centrality AUROC:  "
        f"{descriptive['centrality_auc']:.3f}"
    )

    print()
    print(
        "Leakage-safe LOO result from script 2:"
    )

    print(
        f"  Centrality AUROC:  "
        f"{loo['auroc']:.3f}"
    )

    print(
        f"  Permutation p:     "
        f"{loo['p_value']:.4f}"
    )

    print(
        f"  Null mean AUROC:   "
        f"{loo['null_mean']:.3f}"
    )

    print(
        f"  Null 95th pct:     "
        f"{loo['null_95pct']:.3f}"
    )

    # -------------------------------------------------------------
    # Plot
    # -------------------------------------------------------------

    make_plot(
        feat,
        engagement,
        descriptive,
        loo
    )

    print()
    print(
        "=" * 72
    )

    print(
        "SAVED"
    )

    print(
        "=" * 72
    )

    print(
        RES
        / "goldilocks_engagement_values.csv"
    )

    print(
        OUTPUT_PLOT
    )


if __name__ == "__main__":
    main()
