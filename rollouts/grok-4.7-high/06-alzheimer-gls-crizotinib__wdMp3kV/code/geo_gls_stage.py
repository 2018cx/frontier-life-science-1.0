#!/usr/bin/env python3
"""Extract GLS and related probes from GEO series matrices and test association with Braak stage."""
import gzip
import os
import re
from collections import defaultdict
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ANNOT = {
    "GPL96": "/app/data/raw/geo/annot/GPL96.annot.gz",
    "GPL570": "/app/data/raw/geo/annot/GPL570.annot.gz",
}

GENES = {
    "GLS", "GLS2", "GLUL", "SLC1A2", "SLC1A3", "GFAP", "AQP4", "VIM",
    "SLC17A7", "GRIN1", "GRIN2B", "GAD1", "GAD2", "MAPT", "APP", "GAPDH",
    "ACTB", "RPL13", "SNAP25", "SYP", "C1QA", "TREM2", "AIF1",
}

def load_probe_map(gpl):
    path = ANNOT[gpl]
    mapping = {}
    with gzip.open(path, "rt", errors="replace") as f:
        header = None
        for line in f:
            if line.startswith("ID\t"):
                header = line.rstrip("\n").split("\t")
                continue
            if header is None or line.startswith("!") or line.startswith("^") or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            sym = parts[2].strip()
            # some symbols are multi
            syms = [s.strip() for s in re.split(r"///|//|///", sym) if s.strip()]
            # also split on ///
            syms = []
            for s in sym.split("///"):
                s = s.strip()
                if s:
                    syms.append(s)
            hit = [s for s in syms if s in GENES]
            if hit:
                mapping[parts[0]] = hit[0] if len(hit) == 1 else "|".join(hit)
    return mapping

def parse_series_matrix(path, probe_map):
    meta_rows = defaultdict(list)
    expr = {}  # probe -> list
    samples = None
    in_table = False
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_"):
                key, rest = line.split("\t", 1)
                vals = [v.strip().strip('"') for v in rest.rstrip("\n").split("\t")]
                meta_rows[key].append(vals)
                continue
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                parts = line.rstrip("\n").split("\t")
                pid = parts[0].strip().strip('"')
                if pid == "ID_REF":
                    samples = [p.strip().strip('"') for p in parts[1:]]
                    continue
                if pid in probe_map:
                    vals = []
                    for x in parts[1:]:
                        x = x.strip().strip('"')
                        if x in ("", "null", "NA", "NaN"):
                            vals.append(np.nan)
                        else:
                            try:
                                vals.append(float(x))
                            except ValueError:
                                vals.append(np.nan)
                    expr[pid] = vals
    # metadata: characteristics are repeated rows
    meta = pd.DataFrame({"gsm": samples})
    # titles
    if "!Sample_title" in meta_rows:
        meta["title"] = meta_rows["!Sample_title"][0]
    if "!Sample_geo_accession" in meta_rows:
        meta["gsm"] = meta_rows["!Sample_geo_accession"][0]
    # characteristics are repeated rows but the key can differ by sample
    char_lines = meta_rows.get("!Sample_characteristics_ch1", [])
    if char_lines:
        n = len(char_lines[0])
        per_sample = [dict() for _ in range(n)]
        for row in char_lines:
            for i, item in enumerate(row):
                item = (item or "").strip()
                if not item or ":" not in item:
                    continue
                k, v = item.split(":", 1)
                k = k.strip().lower()
                v = v.strip()
                if k in per_sample[i] and per_sample[i][k] != v:
                    # keep both rather than overwrite conflicting keys
                    k2 = k + "_alt"
                    j = 2
                    while k2 in per_sample[i]:
                        j += 1
                        k2 = f"{k}_alt{j}"
                    per_sample[i][k2] = v
                else:
                    per_sample[i][k] = v
        char_df = pd.DataFrame(per_sample)
        meta = pd.concat([meta.reset_index(drop=True), char_df.reset_index(drop=True)], axis=1)
    # expression frame
    edf = pd.DataFrame(expr, index=samples).T  # probes x samples? wait index is probe if dict orientation
    # expr[pid] aligned to samples from table, but meta gsm may equal samples
    edf = pd.DataFrame({pid: vals for pid, vals in expr.items()})
    # if samples length matches
    if samples is not None and len(samples) == len(edf):
        edf.index = samples
    edf["probe_to_check"] = None
    # rebuild cleanly
    edf = pd.DataFrame(expr, index=samples)  # samples x probes
    edf.index.name = "gsm_matrix"
    return meta, edf

def find_col(df, substrings):
    for c in df.columns:
        cl = str(c).lower()
        if any(s in cl for s in substrings):
            return c
    return None

def to_numeric_braak(series):
    out = []
    for v in series.astype(str):
        v = v.strip().lower()
        m = re.search(r"(\d+)", v)
        if m:
            out.append(float(m.group(1)))
        elif "v-vi" in v or "v–vi" in v or "5-6" in v or "v-vi" in v:
            out.append(5.5)
        elif "iii-iv" in v:
            out.append(3.5)
        elif "i-ii" in v:
            out.append(1.5)
        else:
            # roman
            roman = {"i":1,"ii":2,"iii":3,"iv":4,"v":5,"vi":6}
            tok = re.sub(r"[^ivx]", "", v)
            out.append(float(roman[tok]) if tok in roman else np.nan)
    return pd.Series(out, index=series.index)

def summarize_gene(edf, probe_map, gene):
    probes = [p for p, g in probe_map.items() if g == gene and p in edf.columns]
    if not probes:
        return None, []
    sub = edf[probes].apply(pd.to_numeric, errors="coerce")
    # Log2 each probe independently if it is still on a linear intensity scale.
    logged_probes = []
    for c in sub.columns:
        med = np.nanmedian(sub[c].values)
        if np.isfinite(med) and med > 40:
            sub[c] = np.log2(sub[c].clip(lower=1e-6))
            logged_probes.append(c)
    logged = len(logged_probes) == len(sub.columns)
    gene_mean = sub.mean(axis=1)
    return gene_mean, probes, logged, sub

def assoc(y, braak, covars, label):
    df = pd.DataFrame({"y": y, "braak": braak})
    for k, v in covars.items():
        df[k] = v
    df = df.replace([np.inf, -np.inf], np.nan).dropna()
    n = len(df)
    if n < 8 or df["braak"].nunique() < 2:
        return {"label": label, "n": n, "note": "insufficient"}
    # spearman unadjusted
    rho, p_s = stats.spearmanr(df["y"], df["braak"])
    # OLS with covariates
    Xcols = ["braak"] + list(covars.keys())
    X = df[Xcols].copy()
    # encode sex if object
    for c in X.columns:
        if X[c].dtype == object:
            X[c] = pd.Categorical(X[c]).codes
    X = sm.add_constant(X.astype(float), has_constant="add")
    model = sm.OLS(df["y"].astype(float), X).fit()
    # robust SE
    robust = model.get_robustcov_results(cov_type="HC3")
    # params index
    names = list(X.columns)
    bi = names.index("braak")
    return {
        "label": label,
        "n": n,
        "spearman_rho": float(rho),
        "spearman_p": float(p_s),
        "beta_braak": float(robust.params[bi]),
        "se_braak": float(robust.bse[bi]),
        "p_braak": float(robust.pvalues[bi]),
        "ci_low": float(robust.conf_int()[bi, 0]),
        "ci_high": float(robust.conf_int()[bi, 1]),
        "r2": float(model.rsquared),
        "covariates": ",".join(covars.keys()),
    }

def analyze_one(acc, path, gpl, region_filter=None):
    print(f"\n===== {acc} {gpl} =====")
    probe_map = load_probe_map(gpl)
    meta, edf = parse_series_matrix(path, probe_map)
    print("samples", len(edf), "probes kept", edf.shape[1], "meta cols", list(meta.columns)[:30])
    # align
    # matrix gsm may be accession
    if "gsm" in meta.columns and meta["gsm"].iloc[0] in edf.index:
        meta = meta.set_index("gsm")
        edf = edf.loc[meta.index]
    else:
        # try match length
        if len(meta) == len(edf):
            meta.index = edf.index
        else:
            print("ALIGN FAIL", len(meta), len(edf))
            return None
    braak_col = find_col(meta, ["braak"])
    age_col = find_col(meta, ["age"])
    sex_col = find_col(meta, ["sex", "gender"])
    pmi_col = find_col(meta, ["pmi", "post_mortem", "postmortem"])
    group_col = find_col(meta, ["group", "diagnosis"])
    region_col = find_col(meta, ["brain region", "region"])
    print("cols braak", braak_col, "age", age_col, "sex", sex_col, "pmi", pmi_col, "group", group_col, "region", region_col)
    df = meta.copy()
    df["braak_num"] = to_numeric_braak(df[braak_col]) if braak_col else np.nan
    if age_col:
        df["age_num"] = pd.to_numeric(df[age_col].astype(str).str.extract(r"([0-9.]+)")[0], errors="coerce")
    else:
        df["age_num"] = np.nan
    if sex_col:
        sx = df[sex_col].astype(str).str.lower().str.strip()
        df["sex_m"] = sx.map(lambda s: 1 if s.startswith("m") or s in ("1","male") else (0 if s.startswith("f") or s in ("2","female") else np.nan))
        # GSE106241 sex coded 1 female 2 male in column name. Detect.
        if "1= female" in str(sex_col).lower() or "1=female" in str(sex_col).lower():
            df["sex_m"] = pd.to_numeric(df[sex_col], errors="coerce").map({2: 1, 1: 0})
    else:
        df["sex_m"] = np.nan
    if pmi_col:
        df["pmi_num"] = pd.to_numeric(df[pmi_col].astype(str).str.extract(r"([0-9.]+)")[0], errors="coerce")
    else:
        df["pmi_num"] = np.nan
    if region_col:
        df["region"] = df[region_col].astype(str)
    else:
        df["region"] = "all"
    print(df["braak_num"].value_counts(dropna=False).sort_index().to_string())
    print("age missing", df["age_num"].isna().sum(), "sex missing", df["sex_m"].isna().sum())

    results = []
    gene_values = {}
    for gene in ["GLS", "GLS2", "GFAP", "SLC1A2", "SLC1A3", "AQP4", "SLC17A7", "SNAP25", "SYP", "C1QA", "GLUL", "GRIN2B", "MAPT", "APP"]:
        out = summarize_gene(edf, probe_map, gene)
        if out[0] is None:
            print(gene, "no probes")
            continue
        gser, probes, logged, sub = out
        gene_values[gene] = gser
        df[gene] = gser
        print(f"{gene}: nprobes={len(probes)} logged={logged} probes={probes[:8]} median={np.nanmedian(gser):.3f}")
        # overall and by region
        regions = ["ALL"] + sorted(df["region"].dropna().unique().tolist())
        if region_filter:
            regions = region_filter
        for reg in regions:
            if reg == "ALL":
                subdf = df
            else:
                subdf = df[df["region"] == reg]
            if len(subdf) < 8:
                continue
            cov = {}
            if subdf["age_num"].notna().sum() >= 8 and subdf["age_num"].nunique() > 1:
                cov["age"] = subdf["age_num"]
            if subdf["sex_m"].notna().sum() >= 8 and subdf["sex_m"].nunique() > 1:
                cov["sex_m"] = subdf["sex_m"]
            if subdf["pmi_num"].notna().sum() >= 8 and subdf["pmi_num"].nunique() > 1:
                cov["pmi"] = subdf["pmi_num"]
            res = assoc(subdf[gene], subdf["braak_num"], cov, f"{acc}|{reg}|{gene}")
            res["gene"] = gene
            res["region"] = reg
            res["acc"] = acc
            res["n_probes"] = len(probes)
            res["logged"] = logged
            results.append(res)
            # also unadjusted only if covariates
    resdf = pd.DataFrame(results)
    # save sample level for GLS
    keep_cols = [c for c in ["title", "region", "braak_num", "age_num", "sex_m", "pmi_num", "GLS", "GLS2", "GFAP", "SLC1A2", "SLC17A7", "SNAP25", "C1QA", "AQP4", "GLUL"] if c in df.columns]
    df[keep_cols].to_csv(f"/app/analysis/tables/{acc}_sample_genes.csv")
    resdf.to_csv(f"/app/analysis/tables/{acc}_assoc.csv", index=False)
    # print key rows
    show = resdf[resdf["gene"].isin(["GLS","GFAP","SLC1A2","SLC17A7","SNAP25","C1QA","GLUL","AQP4"])]
    cols = ["label","n","spearman_rho","spearman_p","beta_braak","se_braak","p_braak","ci_low","ci_high","r2","covariates"]
    print(show[cols].to_string(index=False))
    return resdf

if __name__ == "__main__":
    jobs = [
        ("GSE1297", "/app/data/raw/geo/GSE1297_series_matrix.txt.gz", "GPL96"),
        ("GSE29652", "/app/data/raw/geo/GSE29652_series_matrix.txt.gz", "GPL570"),
        ("GSE48350", "/app/data/raw/geo/GSE48350_series_matrix.txt.gz", "GPL570"),
    ]
    # GSE48350 may not be downloaded yet
    allres = []
    for acc, path, gpl in jobs:
        if not os.path.exists(path):
            print("missing", path)
            continue
        allres.append(analyze_one(acc, path, gpl))
    if allres:
        pd.concat([r for r in allres if r is not None], ignore_index=True).to_csv("/app/analysis/tables/all_assoc.csv", index=False)
