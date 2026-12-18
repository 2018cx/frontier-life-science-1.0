#!/usr/bin/env python3
"""Independent PBMC RNA-seq analysis for GEO GSE152418."""
from pathlib import Path
import gzip
import json
import re
import time

import numpy as np
import pandas as pd
import requests
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path("/app/analysis")
RAW = ROOT / "raw_geo"
OUT = ROOT / "results"
OUT.mkdir(parents=True, exist_ok=True)

ISG = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1", "OAS2",
       "OAS3", "IRF7", "STAT1", "STAT2", "RSAD2", "USP18", "XAF1"]
INFLAMMATION = ["IL1B", "IL1RN", "IL6", "TNF", "NLRP3", "CASP1", "GSDMD",
                "PROC", "CXCL8", "CCL2"]
CELL_DEATH = ["BAD", "BAK1", "BAX", "CASP3", "CASP7", "CASP8", "GSDMD",
              "GSDME", "MLKL", "RIPK1", "RIPK3", "TNFRSF1A", "ZBP1"]
PARP = ["PARP1", "PARP2", "PARG", "HPF1"]
PARP_IMMUNE = ["PARP9", "PARP14", "DTX3L"]
FOCUS = sorted(set(ISG + INFLAMMATION + CELL_DEATH + PARP + PARP_IMMUNE))


def metadata():
    text = (RAW / "GSE152418.soft.txt").read_text(errors="replace")
    rows = []
    for block in text.split("^SAMPLE = ")[1:]:
        title = re.search(r"!Sample_title = (.+)", block)
        if not title:
            continue
        row = {"sample": title.group(1).strip()}
        for key, value in re.findall(
                r"!Sample_characteristics_ch1 = ([^:\n]+):\s*([^\n]+)", block):
            row[key.strip()] = value.strip()
        rows.append(row)
    d = pd.DataFrame(rows).set_index("sample")
    d["covid"] = (d["disease state"] == "COVID-19").astype(int)
    d["acute"] = d["disease state"].isin(["COVID-19", "Healthy"])
    d["male"] = (d["gender"] == "M").astype(int)
    d["onset"] = pd.to_numeric(d["days_post_symptom_onset"], errors="coerce")
    d["severity3"] = d["severity"].map({"Moderate": 0, "Severe": 1, "ICU": 2})
    return d


def symbol_map():
    cache = RAW / "gse152418_ensembl_focus_map.json"
    if cache.exists():
        return json.loads(cache.read_text())
    # Query a gene-annotation service in one batch. This supplies identifiers
    # only; all expression and statistical results below are computed here.
    response = requests.post(
        "https://mygene.info/v3/query",
        json={"q": FOCUS, "scopes": "symbol", "species": "human",
              "fields": "symbol,ensembl.gene"},
        timeout=60,
    )
    response.raise_for_status()
    output = {symbol: None for symbol in FOCUS}
    for item in response.json():
        symbol = item.get("query")
        if symbol != item.get("symbol"):
            continue
        ensembl = item.get("ensembl")
        if isinstance(ensembl, list):
            ensembl = ensembl[0] if ensembl else {}
        if isinstance(ensembl, dict):
            output[symbol] = ensembl.get("gene")
    cache.write_text(json.dumps(output, indent=2, sort_keys=True))
    return output


def fit(y, formula, d, label):
    dat = d.assign(y=y).dropna(subset=["y"])
    model = smf.ols(formula, data=dat).fit(cov_type="HC3")
    terms = [x for x in model.params.index if x != "Intercept"]
    return {
        "label": label, "n": int(model.nobs), "r2": model.rsquared,
        "effects": "; ".join(
            f"{x}: beta={model.params[x]:.4g}, SE={model.bse[x]:.4g}, P={model.pvalues[x]:.3g}"
            for x in terms),
    }


meta = metadata()
mapping = symbol_map()
reverse = {v: k for k, v in mapping.items() if v}
with gzip.open(RAW / "GSE152418_p20047_Study1_RawCounts.txt.gz", "rt") as f:
    counts = pd.read_csv(f, sep="\t", index_col=0)
# Some GEO matrices include an ENSG version suffix.
reverse_versioned = {re.sub(r"\.\d+$", "", k): v for k, v in reverse.items()}
counts.index = [re.sub(r"\.\d+$", "", str(x)) for x in counts.index]

samples = [x for x in meta.index if x in counts.columns]
meta = meta.loc[samples]
counts = counts[samples]
lib = counts.sum(axis=0)
norm = np.log2(counts.div(lib, axis=1) * 1e6 + 1)

focus = norm.loc[norm.index.intersection(reverse)].copy()
focus.index = [reverse[x] for x in focus.index]
focus = focus.loc[focus.index.drop_duplicates()].T
focus.to_csv(OUT / "gse152418_focus_log2_cpm_plus1.csv")

acute = meta.acute
focus = focus.loc[acute]
meta = meta.loc[acute]
z = (focus - focus.mean()) / focus.std(ddof=1)
modules = {"ISG": ISG, "INFLAMMATION": INFLAMMATION, "CELL_DEATH": CELL_DEATH,
           "PARP_CORE": PARP, "PARP_IMMUNE": PARP_IMMUNE}
for name, genes in modules.items():
    present = [x for x in genes if x in z]
    z[name] = z[present].mean(axis=1)
analysis = meta.join(z)

models = []
for gene in FOCUS:
    if gene not in focus:
        continue
    models.append(fit(z[gene], "y ~ covid + male", analysis,
                      f"{gene}: acute COVID vs Healthy, sex adjusted"))
    models.append(fit(z[gene], "y ~ severity3 + male + onset",
                      analysis.loc[analysis.covid == 1],
                      f"{gene}: severity ordinal within acute COVID, sex/onset adjusted"))
for name in modules:
    models.append(fit(z[name], "y ~ covid + male", analysis,
                      f"{name} score: acute COVID vs Healthy, sex adjusted"))
    models.append(fit(z[name], "y ~ severity3 + male + onset",
                      analysis.loc[analysis.covid == 1],
                      f"{name} score: severity ordinal within acute COVID, sex/onset adjusted"))
models_df = pd.DataFrame(models)
models_df.to_csv(OUT / "gse152418_adjusted_models.csv", index=False)

relations = []
covid = analysis.loc[analysis.covid == 1]
for score in ["PARP1", "PARP_CORE", "PARP_IMMUNE", "CELL_DEATH", "ISG", "INFLAMMATION"]:
    for partner in ["ISG", "INFLAMMATION", "CELL_DEATH", "severity3"]:
        d = covid[[score, partner]].dropna()
        rho, p = stats.spearmanr(d[score], d[partner])
        relations.append({"score": score, "partner": partner, "n": len(d),
                          "spearman_rho": rho, "p": p})
pd.DataFrame(relations).to_csv(OUT / "gse152418_within_covid_spearman.csv", index=False)

adjusted = []
for outcome, predictor in [("PARP1", "ISG"), ("PARP1", "CELL_DEATH"),
                           ("ISG", "PARP1"), ("PARP1", "severity3")]:
    adjusted.append(fit(z[outcome], f"y ~ {predictor} + male + onset", covid,
                        f"{outcome} ~ {predictor}, sex/onset adjusted, acute COVID"))
pd.DataFrame(adjusted).to_csv(OUT / "gse152418_within_covid_adjusted.csv", index=False)

print("mapped focus genes:", sorted(focus.columns), "count:", focus.shape[1])
print("samples analysed (acute COVID + Healthy):", len(analysis),
      "COVID:", int(analysis.covid.sum()), "Healthy:", int((1-analysis.covid).sum()))
print(pd.DataFrame(models[:10]).to_string(index=False))
print("\nModule models:")
print(models_df[models_df.label.str.contains("score")].to_string(index=False))
print("\nWithin-COVID adjusted PARP1 associations:")
print(pd.DataFrame(adjusted).to_string(index=False))
