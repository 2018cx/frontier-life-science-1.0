#!/usr/bin/env python3
"""Aggregate SEA-AD immune pseudobulks and test prespecified IFN/TYK2 panels."""

import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path("/app")
H5 = ROOT / "data/raw/seasad/pseudobulk/Immune.h5ad"
OUT = ROOT / "analysis"


def decode_column(group, key):
    value = group[key]
    if isinstance(value, h5py.Group):
        categories = [
            x.decode() if isinstance(x, bytes) else x
            for x in value["categories"][:]
        ]
        codes = value["codes"][:]
        return np.array([categories[c] if c >= 0 else None for c in codes])
    return value[:]


metadata_keys = [
    "Donor ID", "Brain Region", "Supertype",
    "Overall AD neuropathological Change", "LATE", "Age at Death", "Sex",
    "PMI", "APOE Genotype", "Braak", "Thal", "CERAD score",
    "Cognitive Status", "Number of nuclei", "method", "library_prep",
    "Primary Study Name",
]

with h5py.File(H5, "r") as h5:
    metadata = pd.DataFrame({k: decode_column(h5["obs"], k) for k in metadata_keys})
    genes = np.array([
        x.decode() if isinstance(x, bytes) else x for x in h5["var/index"][:]
    ])

    for key in ("Age at Death", "PMI", "Number of nuclei"):
        metadata[key] = pd.to_numeric(metadata[key], errors="coerce")

    metadata["pair"] = metadata["Donor ID"] + "|" + metadata["Brain Region"]
    pairs = sorted(metadata["pair"].unique())
    pair_number = {pair: i for i, pair in enumerate(pairs)}
    metadata["pair_code"] = metadata["pair"].map(pair_number).astype(int)

    # The pseudobulk object stores raw UMI sums in X (the original single-cell
    # release stores normalized log counts there). Aggregate across immune
    # supertypes separately for each donor and brain region.
    counts = np.zeros((len(pairs), len(genes)), dtype=np.float64)
    X = h5["X"]
    codes = metadata["pair_code"].to_numpy()
    for start in range(0, X.shape[0], 128):
        stop = min(start + 128, X.shape[0])
        block = np.asarray(X[start:stop, :], dtype=np.float64)
        local_codes = codes[start:stop]
        for code in np.unique(local_codes):
            counts[code, :] += block[local_codes == code].sum(axis=0)

# Construct donor-level group labels. Extensive TDP pathology is defined as
# LATE stages 2 or 3; AD is intermediate or high overall ADNC. Stage 1 and
# unclassifiable cases are held out of the primary hypothesis model.
donor_meta = metadata.sort_values("pair_code").drop_duplicates("Donor ID").copy()
donor_meta = donor_meta.set_index("Donor ID")

ad = donor_meta["Overall AD neuropathological Change"].isin(["Intermediate", "High"])
tdp = donor_meta["LATE"].isin(["LATE Stage 2", "LATE Stage 3"])
donor_group = pd.Series("other", index=donor_meta.index)
donor_group[(~ad) & (~tdp) & donor_meta["LATE"].eq("Not Identified")] = "noAD_noTDP"
donor_group[ad & (~tdp) & donor_meta["LATE"].eq("Not Identified")] = "AD_only"
donor_group[ad & tdp] = "AD_TDP"
donor_group[(~ad) & tdp] = "TDP_noAD"

pair_meta = metadata.groupby("pair_code").agg(
    donor=("Donor ID", "first"),
    region=("Brain Region", "first"),
    nuclei=("Number of nuclei", "sum"),
    age=("Age at Death", "first"),
    sex=("Sex", "first"),
    pmi=("PMI", "first"),
    apoe=("APOE Genotype", "first"),
    braak=("Braak", "first"),
    thal=("Thal", "first"),
    cerad=("CERAD score", "first"),
    method=("method", "first"),
    library_prep=("library_prep", "first"),
).sort_index()
pair_meta["group"] = pair_meta["donor"].map(donor_group)
pair_meta["male"] = pair_meta["sex"].eq("Male").astype(int)
pair_meta["apoe4"] = pair_meta["apoe"].astype(str).str.contains("4").astype(int)

braak_map = {
    "Braak 0": 0, "Braak I": 1, "Braak II": 2, "Braak III": 3,
    "Braak IV": 4, "Braak V": 5, "Braak VI": 6,
}
thal_map = {
    "Thal 0": 0, "Thal 1": 1, "Thal 2": 2,
    "Thal 3": 3, "Thal 4": 4, "Thal 5": 5,
}
cerad_map = {"Absent": 0, "Sparse": 1, "Moderate": 2, "Frequent": 3}
pair_meta["braak_score"] = pair_meta["braak"].map(braak_map)
pair_meta["thal_score"] = pair_meta["thal"].map(thal_map)
pair_meta["cerad_score"] = pair_meta["cerad"].map(cerad_map)

# Prespecified cell composition covariates from the number of nuclei entering
# each supertype pseudobulk.
composition = (
    metadata.pivot_table(
        index="pair_code", columns="Supertype", values="Number of nuclei",
        aggfunc="sum", fill_value=0,
    )
    .reindex(index=np.arange(len(pairs)), fill_value=0)
)
composition_frac = composition.div(composition.sum(axis=1), axis=0)
composition_frac.columns = [
    "frac_" + c.replace("-", "_").replace(" ", "_") for c in composition_frac.columns
]
pair_meta = pair_meta.join(composition_frac)

library = counts.sum(axis=1)
log_expression = np.log2((counts + 1.0) / library[:, None] * 1e6)
gene_index = {gene: i for i, gene in enumerate(genes)}

# These panels were specified from pathway membership before testing this
# dataset. TYK2/JAK-STAT is the receptor-associated module; the ISG panel is
# downstream transcriptional output overlapping type I/III responses.
panels = {
    "type_I_IFN_downstream_ISG": [
        "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "IFIT1", "IFIT2",
        "IFIT3", "IFIT5", "IFITM1", "IFITM3", "IRF7", "BST2", "RSAD2",
        "IFI44", "IFI44L", "IFI6", "IFI16", "IFI35", "CXCL10", "CCL5",
        "DDX58", "DDX60", "HERC5", "HERC6", "USP18", "XAF1", "TRIM22",
        "TRIM56", "SAMD9L", "PARP9", "PARP12", "PARP14", "ZBP1",
        "PLSCR1",
    ],
    "TYK2_JAK_STAT_module": ["TYK2", "JAK1", "STAT1", "STAT2", "IRF9"],
    "NFkB_inflammatory_control": [
        "IL1B", "TNF", "IL6", "CXCL8", "NFKBIA", "NFKB1", "RELA", "NLRP3",
        "CCL2", "CCL3", "CCL4", "C1QA", "C1QB", "C1QC", "CD68", "TYROBP",
        "TREM2", "APOE", "AXL", "SPP1", "GPNMB", "ITGAM",
    ],
    "homeostatic_microglia_control": [
        "P2RY12", "CX3CR1", "TMEM119", "SALL1", "HEXB", "OLFML3",
        "CSF1R", "PROS1",
    ],
}
panels_present = {}
for name, members in panels.items():
    present = [g for g in members if g in gene_index]
    panels_present[name] = present
    missing = sorted(set(members) - set(present))
    print(f"PANEL {name}: {len(present)}/{len(members)} present; missing={missing}")

score_columns = {}
for name, members in panels_present.items():
    indices = [gene_index[g] for g in members]
    score_columns[name] = log_expression[:, indices].mean(axis=1)
score_columns["TYK2_single_gene"] = log_expression[:, gene_index["TYK2"]]
score_frame = pd.DataFrame(score_columns, index=pair_meta.index)

# Exclude the "other" group (LATE stage 1 or unclassifiable) from the primary
# model, retaining the four pathology groups.
keep_groups = ["noAD_noTDP", "AD_only", "AD_TDP", "TDP_noAD"]
model_meta = pair_meta[
    pair_meta["group"].isin(keep_groups)
    & pair_meta[list(composition_frac.columns)].notna().all(axis=1)
].copy()
model_scores = score_frame.loc[model_meta.index]

composition_cols = list(composition_frac.columns)
technical_covariates = [
    "age", "male", "pmi", "log_nuclei", "region", "method",
] + composition_cols[:-1]
pathology_covariates = technical_covariates + [
    "braak_score", "thal_score", "cerad_score", "apoe4",
]
model_meta["log_nuclei"] = np.log2(model_meta["nuclei"] + 1.0)


def fit_score(score, group_reference, covariates):
    df = model_meta.join(pd.Series(score, name="score")).dropna()
    groups = df["group"].astype(pd.CategoricalDtype(
        categories=[group_reference] + [g for g in keep_groups if g != group_reference]
    ))
    design = pd.get_dummies(groups, prefix="group", drop_first=True, dtype=float)
    cov = df[covariates].copy()
    for column in ["region", "method"]:
        dummies = pd.get_dummies(cov[column], prefix=column, drop_first=True, dtype=float)
        cov = pd.concat([cov.drop(columns=column), dummies], axis=1)
    design = sm.add_constant(pd.concat([design, cov], axis=1).astype(float))
    fit = sm.OLS(df["score"].astype(float), design).fit(
        cov_type="cluster", cov_kwds={"groups": df["donor"]}
    )
    terms = {}
    for group in keep_groups:
        if group == group_reference:
            continue
        term = f"group_{group}"
        terms[group] = {
            "beta_log2_cpm": float(fit.params[term]),
            "se_cluster": float(fit.bse[term]),
            "p_cluster": float(fit.pvalues[term]),
            "ci95_low": float(fit.conf_int().loc[term, 0]),
            "ci95_high": float(fit.conf_int().loc[term, 1]),
        }
    return {
        "n_donor_region": int(len(df)),
        "n_donors": int(df["donor"].nunique()),
        "reference": group_reference,
        "terms": terms,
    }


results = {}
for score_name in score_frame.columns:
    results[score_name] = {
        "technical": {
            "vs_noAD_noTDP": fit_score(
                model_scores[score_name], "noAD_noTDP", technical_covariates
            ),
            "vs_AD_only": fit_score(
                model_scores[score_name], "AD_only", technical_covariates
            ),
        },
        "pathology_adjusted": {
            "vs_noAD_noTDP": fit_score(
                model_scores[score_name], "noAD_noTDP", pathology_covariates
            ),
            "vs_AD_only": fit_score(
                model_scores[score_name], "AD_only", pathology_covariates
            ),
        },
    }

# Report simple group summaries in the same model subset.
summaries = {}
for score_name in score_frame.columns:
    x = model_meta.join(model_scores[[score_name]])
    summaries[score_name] = (
        x.groupby("group")[score_name].agg(["count", "mean", "std", "median"])
        .round(5).to_dict(orient="index")
    )

# Save enough for random-set calibration and audit without serializing all
# intermediate model objects.
np.savez_compressed(
    OUT / "seaad_immune_aggregated.npz",
    counts=counts.astype(np.float32),
    genes=genes.astype(str),
    pair_codes=pair_meta.index.to_numpy(),
    group=pair_meta["group"].to_numpy().astype(str),
    donor=pair_meta["donor"].to_numpy().astype(str),
    region=pair_meta["region"].to_numpy().astype(str),
)
pair_meta.to_csv(OUT / "tables/seaad_immune_pair_metadata.csv")
score_frame.to_csv(OUT / "tables/seaad_immune_panel_scores.csv")
with open(OUT / "tables/seaad_immune_panel_results.json", "w") as handle:
    json.dump(
        {"panels_present": panels_present, "summaries": summaries, "models": results},
        handle, indent=2,
    )

print("\nDonor counts:", donor_group.loc[
    donor_meta.index[donor_meta.index.isin(
        pair_meta.loc[model_meta.index, "donor"].unique()
    )]
].value_counts().to_dict())
print("Model rows:", len(model_meta), "donors:", model_meta["donor"].nunique())
for score_name, model_result in results.items():
    for adjustment, comparison in model_result.items():
        for reference, output in comparison.items():
            key = "AD_TDP"
            print(
                score_name, adjustment, reference, key,
                output["terms"][key],
                "SE", output["terms"][key]["se_cluster"],
                "p", output["terms"][key]["p_cluster"],
            )
