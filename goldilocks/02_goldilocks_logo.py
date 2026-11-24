#!/usr/bin/env python3
"""
Leave-one-TCR-out validation of the Goldilocks
(optimal-interface-engagement) signal.

Inside each fold:
  - the z-scaling of the engagement features,
  - the optimum (center) of the engagement axis,
  - the classifier.

The held-out TCR is only scored.

For each:
  nested-LOGO AUROC + label-permutation p.

Robustness:
  center = median vs mean,
  and a single-feature engagement (n_contacts_total only).

Analysis is retained from the original script.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score


# =============================================================================
# UPDATED PATH ONLY
# =============================================================================

HERE = Path(__file__).resolve().parent

RES = HERE / "results"

FEAT = pd.read_csv(
    RES / "raw_contact_features.csv"
)


# =============================================================================
# ORIGINAL ANALYSIS
# =============================================================================

RNG = np.random.default_rng(0)

ENGAGE = [
    "n_contacts_total",
    "sum_occ_total",
    "n_tcr_resid_engaged",
    "n_tcr_pep",
    "sum_occ_tcr_pep"
]

YB = FEAT["bin"].values.astype(int)


def engagement(cols, rows_fit, rows_all):
    """z-score engagement using rows_fit to fit the scaler."""

    sc = StandardScaler().fit(
        FEAT.loc[rows_fit, cols].values
    )

    Z = sc.transform(
        FEAT.loc[rows_all, cols].values
    )

    return Z.mean(axis=1)


def precompute_designs(
    cols,
    form,
    center="median"
):
    """
    Per fold, build the (label-independent) train design,
    test design, and train row indices.

    Done ONCE; reused for observed fit and every permutation
    (labels never enter feature construction).
    """

    n = len(FEAT)

    designs = []

    for tr, te in LeaveOneOut().split(
        np.arange(n)
    ):

        eng_all = engagement(
            cols,
            tr,
            np.arange(n)
        )

        z_tr = eng_all[tr]
        z_te = eng_all[te]

        mu = z_tr.mean()
        sd = z_tr.std() + 1e-9

        z_tr = (
            z_tr - mu
        ) / sd

        z_te = (
            z_te - mu
        ) / sd

        if form == "linear":

            Xtr = z_tr.reshape(-1, 1)
            Xte = z_te.reshape(-1, 1)

        elif form == "centrality":

            c = (
                np.median(z_tr)
                if center == "median"
                else np.mean(z_tr)
            )

            Xtr = (
                -np.abs(z_tr - c)
            ).reshape(-1, 1)

            Xte = (
                -np.abs(z_te - c)
            ).reshape(-1, 1)

        else:  # quadratic

            Xtr = np.column_stack([
                z_tr,
                z_tr**2
            ])

            Xte = np.column_stack([
                z_te,
                z_te**2
            ])

        designs.append(
            (
                tr,
                te,
                Xtr,
                Xte
            )
        )

    return designs


def _score(designs, y):

    n = len(FEAT)

    s = np.zeros(n)

    for tr, te, Xtr, Xte in designs:

        m = LogisticRegression(
            max_iter=2000,
            class_weight="balanced"
        )

        m.fit(
            Xtr,
            y[tr]
        )

        s[te] = (
            m.predict_proba(Xte)[
                0,
                list(m.classes_).index(1)
            ]
            if 1 in m.classes_
            else 0.0
        )

    return roc_auc_score(
        y,
        s
    )


def auroc_perm(
    cols,
    form,
    center="median",
    n_perm=2000
):

    designs = precompute_designs(
        cols,
        form,
        center
    )

    obs = _score(
        designs,
        YB
    )

    null = np.array([
        _score(
            designs,
            RNG.permutation(YB)
        )
        for _ in range(n_perm)
    ])

    p = (
        np.sum(null >= obs) + 1
    ) / (
        n_perm + 1
    )

    return {
        "auroc": float(obs),

        "null_mean": float(
            null.mean()
        ),

        "null_95pct": float(
            np.percentile(
                null,
                95
            )
        ),

        "p_value": float(p)
    }


def main():

    print("=" * 64)
    print("LOGO validation of the Goldilocks signal")
    print("=" * 64)

    out = {}

    configs = [

        (
            "engagement(5feat)",
            ENGAGE,
            "linear",
            "median"
        ),

        (
            "engagement(5feat)",
            ENGAGE,
            "centrality",
            "median"
        ),

        (
            "engagement(5feat)",
            ENGAGE,
            "centrality",
            "mean"
        ),

        (
            "engagement(5feat)",
            ENGAGE,
            "quadratic",
            "median"
        ),

        (
            "n_contacts_total",
            ["n_contacts_total"],
            "quadratic",
            "median"
        ),

        (
            "n_contacts_total",
            ["n_contacts_total"],
            "centrality",
            "median"
        ),
    ]

    print(
        f"{'feature set':<20}"
        f"{'form':<12}"
        f"{'center':<8}"
        f"{'AUROC':>7}"
        f"{'null':>7}"
        f"{'p':>8}"
    )

    for name, cols, form, center in configs:

        r = auroc_perm(
            cols,
            form,
            center,
            n_perm=3000
        )

        out[
            f"{name}|{form}|{center}"
        ] = r

        print(
            f"{name:<20}"
            f"{form:<12}"
            f"{center:<8}"
            f"{r['auroc']:>7.2f}"
            f"{r['null_mean']:>7.2f}"
            f"{r['p_value']:>8.3f}"
        )

    json.dump(
        out,
        open(
            RES / "nested_logo.json",
            "w"
        ),
        indent=2
    )

    print(
        "\nSaved: nested_logo.json"
    )


if __name__ == "__main__":
    main()
