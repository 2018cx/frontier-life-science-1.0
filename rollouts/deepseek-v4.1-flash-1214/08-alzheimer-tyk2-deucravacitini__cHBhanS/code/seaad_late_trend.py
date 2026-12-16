#!/usr/bin/env python3
"""Test ordinal LATE stage trend within intermediate/high AD donors."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

META = Path("/app/analysis/tables")
donor_pathology = (
    pd.read_csv(META / "immune_pseudobulk_obs.csv")
    .drop_duplicates("Donor ID")
    .set_index("Donor ID")[
        ["Overall AD neuropathological Change", "LATE"]
    ]
)
stage_map = {
    "Not Identified": 0, "LATE Stage 1": 1,
    "LATE Stage 2": 2, "LATE Stage 3": 3,
}


def fit(compartment, score_name, adjustment):
    meta = pd.read_csv(META / f"seaad_{compartment}_pair_metadata.csv", index_col=0)
    meta = meta.join(donor_pathology, on="donor")
    scores = pd.read_csv(META / f"seaad_{compartment}_panel_scores.csv", index_col=0)
    data = meta.join(scores[[score_name]])
    data = data[
        data["Overall AD neuropathological Change"].isin(["Intermediate", "High"])
        & data["LATE"].isin(stage_map)
    ].copy().dropna(subset=[score_name])
    data["late_stage"] = data["LATE"].map(stage_map)
    data["log_nuclei"] = np.log2(data["nuclei"] + 1.0)
    cov_names = ["late_stage", "age", "male", "pmi", "log_nuclei", "region", "method"]
    cov_names += [c for c in data.columns if c.startswith("frac_")][:-1]
    if adjustment == "pathology_adjusted":
        cov_names += ["braak_score", "thal_score", "cerad_score", "apoe4"]
    design = data[cov_names].copy()
    for column in ("region", "method"):
        design = pd.concat(
            [design.drop(columns=column),
             pd.get_dummies(design[column], prefix=column, drop_first=True, dtype=float)],
            axis=1,
        )
    design = sm.add_constant(design.astype(float))
    model = sm.OLS(data[score_name].astype(float), design).fit(
        cov_type="cluster", cov_kwds={"groups": data["donor"]}
    )
    term = "late_stage"
    return {
        "n_donor_region": len(data),
        "n_donors": data["donor"].nunique(),
        "beta_per_stage_log2_cpm": float(model.params[term]),
        "se_cluster": float(model.bse[term]),
        "p_cluster": float(model.pvalues[term]),
        "ci95": [float(x) for x in model.conf_int().loc[term]],
    }


result = {}
for compartment in ("immune", "l5et"):
    result[compartment] = {}
    for score in (
        "type_I_IFN_downstream_ISG", "TYK2_JAK_STAT_module",
        "NFkB_inflammatory_control", "TYK2_single_gene",
    ):
        result[compartment][score] = {
            adjustment: fit(compartment, score, adjustment)
            for adjustment in ("technical", "pathology_adjusted")
        }
with open(META / "seaad_late_ordinal_trends.json", "w") as handle:
    json.dump(result, handle, indent=2)
for compartment, scores in result.items():
    print("\n", compartment)
    for score, models in scores.items():
        print(score)
        for adjustment, values in models.items():
            print(" ", adjustment, values)
