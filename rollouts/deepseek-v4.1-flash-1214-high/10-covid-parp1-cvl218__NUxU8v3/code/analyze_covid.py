#!/usr/bin/env python3
"""Analysis of the GEO GSE157103 leukocyte RNA-seq TPM matrix.

The matrix and its SOFT metadata are downloaded directly from NCBI GEO by the
run script.  This script makes no pathway-database or literature calls.
"""
from pathlib import Path
import gzip
import re

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats


ROOT = Path("/app/analysis")
RAW = ROOT / "raw_geo"
OUT = ROOT / "results"
OUT.mkdir(parents=True, exist_ok=True)

ISG = [
    "ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1", "OAS2",
    "OAS3", "IRF7", "STAT1", "STAT2", "RSAD2", "USP18", "XAF1",
]
INFLAMMATION = ["IL1B", "IL1RN", "IL6", "TNF", "NLRP3", "CASP1", "GSDMD",
                "PROC", "CXCL8", "CCL2"]
CELL_DEATH = ["BAD", "BAK1", "BAX", "CASP3", "CASP7", "CASP8", "GSDMD",
              "GSDME", "MLKL", "RIPK1", "RIPK3", "TNFRSF1A", "ZBP1"]
PARP = ["PARP1", "PARP2", "PARG", "HPF1"]
PARP_IMMUNE = ["PARP9", "PARP14", "DTX3L"]
FOCUS = sorted(set(ISG + INFLAMMATION + CELL_DEATH + PARP + PARP_IMMUNE))


def parse_soft():
    """Extract fields from each GSMSample block without reading sample tables."""
    text = (RAW / "GSE157103.soft.txt").read_text(errors="replace")
    rows = []
    for block in text.split("^SAMPLE = ")[1:]:
        fields = {}
        title = re.search(r"!Sample_title = (.+)", block)
        if not title:
            continue
        title = title.group(1).strip()
        if title.startswith("COVID_"):
            key = "C" + str(int(title.split("_")[1]))
            status = 1
        elif title.startswith("NONCOVID_"):
            key = "NC" + str(int(title.split("_")[1]))
            status = 0
        else:
            raise ValueError(title)
        fields["sample"] = key
        fields["title"] = title
        fields["covid"] = status
        for label, value in re.findall(
                r"!Sample_characteristics_ch1 = ([^:\n]+):\s*([^\n]+)", block):
            fields[label.strip().lower()] = value.strip()

        def numeric(label):
            x = fields.get(label, "unknown")
            if x.lower() in {"unknown", "", ":", "na"}:
                return np.nan
            if x == ">89":
                return 90.0
            try:
                return float(x)
            except ValueError:
                return np.nan

        for name, label in {
            "age": "age (years)", "apache": "apacheii", "charlson": "charlson score",
            "vent": "mechanical ventilation", "vfd": "ventilator-free days",
            "dm": "dm", "hfd": "hospital-free days post 45 day followup (days)",
            "ferritin": "ferritin (ng/ml)", "crp": "crp (mg/l)",
            "sofa": "sofa", "fibrinogen": "fibrinogen",
        }.items():
            fields[name] = numeric(label)
        fields["icu"] = 1 if fields.get("icu", "").lower() == "yes" else (
            0 if fields.get("icu", "").lower() == "no" else np.nan)
        fields["vent"] = 1 if fields.get("mechanical ventilation", "").lower() == "yes" else (
            0 if fields.get("mechanical ventilation", "").lower() == "no" else np.nan)
        fields["male"] = 1 if fields.get("sex", "").lower() == "male" else (
            0 if fields.get("sex", "").lower() == "female" else np.nan)
        fields["death_or_hfd0"] = (
            1 if pd.notna(fields["hfd"]) and fields["hfd"] == 0 else
            (0 if pd.notna(fields["hfd"]) and fields["hfd"] > 0 else np.nan))
        rows.append(fields)
    meta = pd.DataFrame(rows).set_index("sample")
    return meta


def load_expression():
    # The first line is the header whose leading literal is "#symbol".
    df = pd.read_csv(RAW / "GSE157103_genes.tpm.tsv.gz", sep="\t",
                     header=0, index_col=0)
    df.index = df.index.astype(str).str.strip('"')
    # GEO has versioned symbol suffixes for a few duplicated symbols. Keep all
    # rows and aggregate exact symbols on demand; for focus genes check duplicates.
    df.columns = [x.strip() for x in df.columns]
    return np.log2(df.astype(float) + 1)


def fit(y, formula, d, label):
    dat = d.assign(y=y).dropna(subset=["y"])
    model = smf.ols(formula, data=dat).fit(cov_type="HC3")
    terms = [x for x in model.params.index if x != "Intercept"]
    return {
        "label": label,
        "n": int(model.nobs),
        "r2": model.rsquared,
        "effects": "; ".join(
            f"{term}: beta={model.params[term]:.4g}, SE={model.bse[term]:.4g}, "
            f"P={model.pvalues[term]:.3g}"
            for term in terms
        ),
    }


meta = parse_soft()
expr = load_expression()
common = [s for s in meta.index if s in expr.columns]
meta = meta.loc[common]
expr = expr[common]

missing = sorted(set(FOCUS) - set(expr.index))
if missing:
    print("Missing prespecified focus genes:", missing)

# Aggregate duplicated exact symbols, if any.
expr_focus = expr.loc[expr.index.isin(FOCUS)].groupby(level=0).mean()
focus = expr_focus.loc[FOCUS].T

# Z-score each transcript and construct simple equal-weight biological scores.
z = (focus - focus.mean()) / focus.std(ddof=1)
modules = {
    "ISG": ISG, "INFLAMMATION": INFLAMMATION, "CELL_DEATH": CELL_DEATH,
    "PARP_CORE": PARP, "PARP_IMMUNE": PARP_IMMUNE,
}
for name, genes in modules.items():
    present = [g for g in genes if g in z]
    z[name] = z[present].mean(axis=1)

# Marker-based sensitivity scores for the major blood-cell fractions. These
# are not a deconvolution and are used only to ask whether an expression
# association survives an approximate adjustment for cell composition.
cell_markers = {
    "T_marker": ["CD3D", "CD3E", "CD3G", "CD2", "TRAC"],
    "B_marker": ["CD19", "MS4A1", "CD79A"],
    "NK_marker": ["GNLY", "KLRD1", "NK7"],
    "monocyte_marker": ["CD14", "LYZ", "S100A8", "S100A9"],
    "neutrophil_marker": ["FCGR3B", "CXCR2", "CSF3R", "NAMPT"],
    "platelet_marker": ["PPBP", "PF4"],
}
for name, genes in cell_markers.items():
    present = [g for g in genes if g in expr.index]
    # Re-z-score these additional markers across samples.
    vals = expr.loc[present].groupby(level=0).mean().T
    vals = (vals - vals.mean()) / vals.std(ddof=1)
    z[name] = vals.mean(axis=1)

# Write transcript summary and analysis-ready values.
focus.to_csv(OUT / "gse157103_focus_log2_tpm_plus1.csv")
analysis = meta.join(z)

comparisons = []
for gene in FOCUS:
    if gene not in focus:
        continue
    comparisons.append(fit(focus[gene], "y ~ covid + icu + age + male + charlson",
                           analysis, f"{gene}: COVID status, ICU/age/sex/Charlson adjusted"))
    comparisons.append(fit(focus[gene], "y ~ icu + age + male + charlson",
                           analysis.loc[analysis.covid == 1],
                           f"{gene}: ICU within COVID, age/sex/Charlson adjusted"))
    comparisons.append(fit(focus[gene], "y ~ vent + age + male + charlson",
                           analysis.loc[analysis.covid == 1],
                           f"{gene}: mechanical ventilation within COVID, age/sex/Charlson adjusted"))
pd.DataFrame(comparisons).to_csv(OUT / "gse157103_adjusted_models.csv", index=False)

module_models = []
for name in list(modules) + list(modules):
    # Each module is first evaluated for status and ICU; repeated intentionally
    # to provide a single readable table.
    if len(module_models) == 5:
        break
    module_models.append(fit(z[name], "y ~ covid + icu + age + male + charlson",
                             analysis, f"{name} score: COVID status, ICU/age/sex/Charlson adjusted"))
for name in modules:
    module_models.append(fit(z[name], "y ~ icu + age + male + charlson",
                             analysis.loc[analysis.covid == 1],
                             f"{name} score: ICU within COVID, age/sex/Charlson adjusted"))
pd.DataFrame(module_models).to_csv(OUT / "gse157103_module_models.csv", index=False)

# Within-COVID associations with inflammation markers and PARP/ISG/death scores.
cor_rel = []
covid = analysis.loc[analysis.covid == 1]
for score in ["PARP1", "PARP_CORE", "PARP_IMMUNE", "CELL_DEATH", "ISG", "INFLAMMATION"]:
    for partner in ["ISG", "INFLAMMATION", "CELL_DEATH", "CRP" if False else "crp",
                    "ferritin", "sofa", "hfd", "vent"]:
        d = covid[[score, partner]].dropna()
        rho, p = stats.spearmanr(d[score], d[partner])
        cor_rel.append({"score": score, "partner": partner, "n": len(d),
                        "spearman_rho": rho, "p": p})
pd.DataFrame(cor_rel).to_csv(OUT / "gse157103_within_covid_spearman.csv", index=False)

# Adjusted correlation of PARP1 with ISG score within COVID.
partial_models = []
for outcome, predictor in [
    ("PARP1", "ISG"), ("ISG", "PARP1"),
    ("PARP1", "CELL_DEATH"), ("CELL_DEATH", "PARP1"),
    ("ISG", "ICU"), ("CELL_DEATH", "ICU"), ("PARP1", "ICU"),
]:
    d = covid.copy()
    if predictor in {"ICU", "vent"}:
        d[predictor] = d[predictor.lower()]
    formula = f"y ~ {predictor} + age + male + charlson"
    y = focus[outcome] if outcome in focus else z[outcome]
    partial_models.append(fit(y, formula, d,
                              f"{outcome} ~ {predictor}, age/sex/Charlson adjusted, within COVID"))
pd.DataFrame(partial_models).to_csv(OUT / "gse157103_within_covid_adjusted_associations.csv", index=False)

composition_models = []
composition_formula = (
    "y ~ covid + icu + age + male + charlson + T_marker + B_marker + "
    "NK_marker + monocyte_marker + neutrophil_marker + platelet_marker"
)
composition_models.append(fit(
    focus["PARP1"], composition_formula, analysis,
    "PARP1: COVID status, ICU/demographic/Charlson/cell-marker sensitivity adjusted"))
composition_models.append(fit(
    focus["PARP1"], composition_formula.replace("covid + ", ""),
    analysis.loc[analysis.covid == 1],
    "PARP1: ICU within COVID, demographic/Charlson/cell-marker sensitivity adjusted"))
composition_models.append(fit(
    focus["PARP1"], "y ~ ISG + age + male + charlson + T_marker + B_marker + "
                    "NK_marker + monocyte_marker + neutrophil_marker + platelet_marker",
    analysis.loc[analysis.covid == 1],
    "PARP1 ~ ISG within COVID, demographic/cell-marker sensitivity adjusted"))
pd.DataFrame(composition_models).to_csv(
    OUT / "gse157103_composition_sensitivity.csv", index=False)

# Group medians for auditability.
summary_rows = []
for group_name, mask in [
    ("COVID", analysis.covid == 1), ("non-COVID", analysis.covid == 0),
    ("COVID ICU", (analysis.covid == 1) & (analysis.icu == 1)),
    ("COVID non-ICU", (analysis.covid == 1) & (analysis.icu == 0)),
]:
    row = {"group": group_name, "n": int(mask.sum())}
    for name in ["PARP_CORE", "PARP_IMMUNE", "ISG", "CELL_DEATH",
                 "INFLAMMATION"]:
        row[name] = analysis.loc[mask, name].median()
    row["PARP1_log2_tpm"] = focus.loc[mask, "PARP1"].median()
    summary_rows.append(row)
pd.DataFrame(summary_rows).to_csv(OUT / "gse157103_group_medians.csv", index=False)

print("samples:", len(analysis), "COVID:", int(analysis.covid.sum()),
      "non-COVID:", int((1-analysis.covid).sum()))
print("\nGroup medians of transcript-level module scores:")
print(pd.DataFrame(summary_rows).to_string(index=False))
print("\nKey status models:")
key = pd.read_csv(OUT / "gse157103_module_models.csv")
print(key.iloc[:10].to_string(index=False))
print("\nPARP1/immune adjusted within-COVID models:")
print(pd.DataFrame(partial_models).to_string(index=False))
