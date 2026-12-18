#!/usr/bin/env python3
"""Analysis of per-sample raw count files from GEO GSE163151."""
from pathlib import Path
import gzip
import re

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path("/app/analysis")
RAW = ROOT / "raw_geo" / "gse163151"
OUT = ROOT / "results"

ISG = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1", "OAS2",
       "OAS3", "IRF7", "STAT1", "STAT2", "RSAD2", "USP18", "XAF1"]
INFLAMMATION = ["IL1B", "IL1RN", "IL6", "TNF", "NLRP3", "CASP1", "GSDMD",
                "PROC", "CXCL8", "CCL2"]
CELL_DEATH = ["BAD", "BAK1", "BAX", "CASP3", "CASP7", "CASP8", "GSDMD",
              "GSDME", "MLKL", "RIPK1", "RIPK3", "TNFRSF1A", "ZBP1"]
PARP = ["PARP1", "PARP2", "PARG", "HPF1"]
PARP_IMMUNE = ["PARP9", "PARP14", "DTX3L"]
FOCUS = sorted(set(ISG + INFLAMMATION + CELL_DEATH + PARP + PARP_IMMUNE))
CELL_MARKERS = {
    "T_marker": ["CD3D", "CD3E", "CD3G", "CD2", "TRAC"],
    "B_marker": ["CD19", "MS4A1", "CD79A"],
    "NK_marker": ["GNLY", "KLRD1", "NK7"],
    "monocyte_marker": ["CD14", "LYZ", "S100A8", "S100A9"],
    "neutrophil_marker": ["FCGR3B", "CXCR2", "CSF3R", "NAMPT"],
    "epithelial_marker": ["EPCAM", "KRT8", "KRT18", "KRT19"],
}
WANTED = set(FOCUS + sum(CELL_MARKERS.values(), []))


def metadata():
    text = (RAW.parent / "GSE163151.soft.txt").read_text(errors="replace")
    rows = []
    for block in text.split("^SAMPLE = ")[1:]:
        gsm = block.splitlines()[0]
        title_match = re.search(r"!Sample_title = (.+)", block)
        source_match = re.search(r"!Sample_source_name_ch1 = (.+)", block)
        if not (title_match and source_match):
            continue
        row = {"gsm": gsm, "title": title_match.group(1).strip(),
               "source": source_match.group(1).strip()}
        for key, value in re.findall(
                r"!Sample_characteristics_ch1 = ([^:\n]+):\s*([^\n]+)", block):
            row[key.strip()] = value.strip()
        rows.append(row)
    return pd.DataFrame(rows).set_index("gsm")


def read_counts():
    rows = {}
    for path in sorted(RAW.glob("*_counts.txt.gz")):
        gsm = path.name.split("_")[0]
        values = {}
        total = 0
        with gzip.open(path, "rt") as handle:
            next(handle, None)
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 2:
                    continue
                gene, value = fields
                try:
                    count = int(value)
                except ValueError:
                    continue
                total += count
                if gene in WANTED:
                    values[gene] = count
        rows[gsm] = {"__total__": total, **values}
    d = pd.DataFrame.from_dict(rows, orient="index")
    totals = d.pop("__total__")
    return np.log2(d.div(totals, axis=0) * 1e6 + 1)


def fit(y, formula, d, label):
    dat = d.assign(y=y).dropna(subset=["y"])
    model = smf.ols(formula, data=dat).fit(cov_type="HC3")
    terms = [x for x in model.params.index if x != "Intercept"]
    return {"label": label, "n": int(model.nobs), "r2": model.rsquared,
            "effects": "; ".join(
                f"{x}: beta={model.params[x]:.4g}, SE={model.bse[x]:.4g}, P={model.pvalues[x]:.3g}"
                for x in terms)}


meta = metadata()
expr = read_counts()
samples = [x for x in meta.index if x in expr.index]
meta = meta.loc[samples]
expr = expr.loc[samples]


def prepare(tissue):
    keep = meta.source.eq(tissue)
    m = meta.loc[keep].copy()
    x = expr.loc[keep]
    z = (x - x.mean()) / x.std(ddof=1)
    modules = {"ISG": ISG, "INFLAMMATION": INFLAMMATION, "CELL_DEATH": CELL_DEATH,
               "PARP_CORE": PARP, "PARP_IMMUNE": PARP_IMMUNE}
    for name, genes in modules.items():
        z[name] = z[[g for g in genes if g in z]].mean(axis=1)
    for name, genes in CELL_MARKERS.items():
        if all(g in z for g in genes):
            z[name] = z[genes].mean(axis=1)
    m["viral_ari"] = (m["disease state"] == "Viral acute respiratory illness").astype(int)
    m["nonviral_ari"] = (m["disease state"] == "Non-viral acute respiratory illness").astype(int)
    m["donor"] = (m["disease state"] == "Donor control").astype(int)
    m["sepsis"] = (m["disease state"] == "Bacterial sepsis").astype(int)
    m["covid"] = (m["disease state"] == "COVID-19").astype(int)
    severity = {"Outpatient": 0, "Hospitalized, not ICU": 1, "ICU": 2}
    m["severity"] = m["disease severity"].map(severity)
    m = m.join(z)
    return m, x


all_models = []
all_rel = []
for tissue in ["NP swab", "Whole Blood"]:
    d, x = prepare(tissue)
    base = "y ~ covid + viral_ari + donor" if tissue == "NP swab" else "y ~ covid + viral_ari + sepsis"
    if tissue == "NP swab":
        # Non-viral ARI is the reference. All four disease groups are retained.
        use = d
    else:
        # Donor/control is reference; include COVID, viral ARI and bacterial sepsis.
        use = d[d.donor == 0]
        base = "y ~ covid + viral_ari + sepsis"
    for gene in ["PARP1"] + [x for x in FOCUS if x != "PARP1"]:
        if gene in x:
            y = x.loc[use.index, gene]
            all_models.append(fit(y, base, use, f"{tissue}: {gene} disease contrast"))
    for module in ["ISG", "INFLAMMATION", "CELL_DEATH", "PARP_CORE", "PARP_IMMUNE"]:
        all_models.append(fit(d.loc[use.index, module], base, use,
                              f"{tissue}: {module} score disease contrast"))

    # Severity is defined only for the 80 severity-labelled NP COVID samples.
    if tissue == "NP swab":
        sev = d[d.severity.notna()].copy()
        for gene in ["PARP1"] + [x for x in FOCUS if x != "PARP1"]:
            if gene in x:
                all_models.append(fit(
                    x.loc[sev.index, gene], "y ~ severity", sev,
                    f"{tissue}: {gene} severity ordinal within COVID"))
        for module in ["ISG", "INFLAMMATION", "CELL_DEATH", "PARP_CORE", "PARP_IMMUNE"]:
            all_models.append(fit(sev[module], "y ~ severity", sev,
                                  f"{tissue}: {module} severity ordinal within COVID"))

        markers = [m for m in CELL_MARKERS if m in sev]
        comp_formula = "y ~ severity + " + " + ".join(markers)
        all_models.append(fit(
            x.loc[sev.index, "PARP1"], comp_formula, sev,
            f"{tissue}: PARP1 severity, marker-composition sensitivity adjusted"))
        all_models.append(fit(
            sev["ISG"], "y ~ severity + " + " + ".join(markers), sev,
            f"{tissue}: ISG severity, marker-composition sensitivity adjusted"))

    covid = d[d.covid == 1]
    for score in ["PARP1", "PARP_CORE", "PARP_IMMUNE", "CELL_DEATH"]:
        for partner in ["ISG", "INFLAMMATION", "CELL_DEATH"]:
            pair = covid[[score, partner]].dropna()
            rho, p = stats.spearmanr(pair[score], pair[partner])
            all_rel.append({"tissue": tissue, "score": score, "partner": partner,
                            "n": len(pair), "spearman_rho": rho, "p": p})

pd.DataFrame(all_models).to_csv(OUT / "gse163151_adjusted_models.csv", index=False)
pd.DataFrame(all_rel).to_csv(OUT / "gse163151_within_covid_spearman.csv", index=False)

models = pd.DataFrame(all_models)
print("sample counts by tissue/disease:")
print(meta.groupby(["source", "disease state"]).size())
print("\nKey disease contrasts for PARP1 and module scores:")
print(models[models.label.str.contains("PARP1 disease|score disease")].to_string(index=False))
print("\nSeverity models:")
print(models[models.label.str.contains("severity")].to_string(index=False))
print("\nWithin-COVID PARP1 Spearman correlations and n:")
print(pd.DataFrame(all_rel).query("score == 'PARP1'").to_string(index=False))
