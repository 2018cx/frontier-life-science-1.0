#!/usr/bin/env python3
"""Differential expression and pathway scoring for PARP1 / PARylation / cell death
in SARS-CoV-2 infection (GSE147507 raw counts) and hospitalized COVID-19 (GSE157103).
"""
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

OUT = Path("/app/analysis/results")
OUT.mkdir(parents=True, exist_ok=True)

# Gene sets defined from biology of the pathway (symbols), not from a precomputed COVID signature.
PARP_CORE = ["PARP1", "PARP2", "PARP3", "TNKS", "TNKS2", "PARG", "ARH3", "ADPRHL2", "MACROD1", "MACROD2", "OARD1"]
# enzymes that write or erase PAR; ADPRHL2 is ARH3 alias
PAR_WRITERS = ["PARP1", "PARP2", "PARP3", "TNKS", "TNKS2", "PARP9", "PARP10", "PARP12", "PARP14"]
PAR_ERASERS = ["PARG", "ADPRHL2", "MACROD1", "MACROD2", "TARG1", "OARD1"]
# NAD consumption / salvage, relevant because PARP uses NAD+
NAD_METAB = ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NADK", "SIRT1", "SIRT2", "CD38", "BST1", "NNMT"]
# DNA damage sensors that recruit PARP1
DNA_DAMAGE = ["H2AX", "H2AFX", "ATM", "ATR", "CHEK1", "CHEK2", "TP53", "XRCC1", "LIG3", "XRCC5", "XRCC6", "PRKDC", "MDC1", "NBN", "RAD51"]
# regulated cell-death modules. PARP1 hyperactivation is classically tied to parthanatos (AIFM1, MIF)
# and can feed apoptosis / necroptosis.
PARTHANATOS = ["PARP1", "AIFM1", "MIF", "HMGB1"]
APOPTOSIS = ["CASP3", "CASP7", "CASP8", "CASP9", "BAX", "BAK1", "BCL2", "BCL2L1", "BID", "CYCS", "APAF1", "FADD", "TNFRSF10A", "TNFRSF10B", "FAS"]
NECROPTOSIS = ["RIPK1", "RIPK3", "MLKL", "ZBP1", "FADD", "CASP8"]
# innate antiviral / interferon and inflammatory modules used as positive-control pathways
# that should move if infection took
ISG = ["IFIT1", "IFIT2", "IFIT3", "IFITM1", "IFITM3", "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "RSAD2", "IFI44", "IFI44L", "IFI6", "IRF7", "STAT1", "STAT2", "DDX58", "IFIH1", "CXCL10", "CXCL11"]
INFLAM = ["IL1B", "IL6", "TNF", "CXCL8", "IL1A", "CCL2", "CCL3", "CCL4", "NFKB1", "NFKBIA", "RELA", "IL18", "NLRP3", "CXCL1", "CXCL2", "PTGS2", "ICAM1"]
# negative-control housekeeping-ish genes that should not form a coherent infection signature
HOUSE = ["ACTB", "GAPDH", "RPLP0", "RPL13A", "B2M", "HPRT1", "TBP", "UBC", "PPIA", "YWHAZ"]

SETS = {
    "PARP_writers": PAR_WRITERS,
    "PAR_erasers": PAR_ERASERS,
    "NAD_metabolism": NAD_METAB,
    "DNA_damage_PARP_recruitment": DNA_DAMAGE,
    "parthanatos": PARTHANATOS,
    "apoptosis": APOPTOSIS,
    "necroptosis": NECROPTOSIS,
    "ISG_antiviral": ISG,
    "inflammatory": INFLAM,
    "housekeeping_control": HOUSE,
}

def bh(p):
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if mask.sum() == 0:
        return out
    _, q, _, _ = multipletests(p[mask], method="fdr_bh")
    out[mask] = q
    return out

def load_counts(path):
    df = pd.read_csv(path, sep="\t", index_col=0, compression="gzip")
    df.index = df.index.astype(str)
    # drop duplicate symbols keeping the row with highest total counts
    if df.index.duplicated().any():
        df["_tot"] = df.sum(axis=1)
        df = df.sort_values("_tot", ascending=False)
        df = df[~df.index.duplicated(keep="first")].drop(columns="_tot")
    return df

def library_size_norm_logcpm(counts):
    lib = counts.sum(axis=0)
    cpm = counts.div(lib, axis=1) * 1e6
    return np.log2(cpm + 1.0), lib

def welch_de(logcpm, a_cols, b_cols, min_mean_count=5):
    """b vs a: positive log2FC means higher in b (typically infection/disease)."""
    A = logcpm[a_cols]
    B = logcpm[b_cols]
    # filter on raw-ish logcpm mean
    mean_all = logcpm[a_cols + b_cols].mean(axis=1)
    keep = mean_all >= np.log2(min_mean_count + 1)  # very light filter; also require some counts later
    genes = logcpm.index[keep]
    A = A.loc[genes]
    B = B.loc[genes]
    mean_a = A.mean(axis=1)
    mean_b = B.mean(axis=1)
    logfc = mean_b - mean_a
    # Welch t
    tstat, p = stats.ttest_ind(B.values, A.values, axis=1, equal_var=False, nan_policy="omit")
    # effect size: hedges-ish using pooled sd of welch
    va = A.var(axis=1, ddof=1)
    vb = B.var(axis=1, ddof=1)
    na, nb = A.shape[1], B.shape[1]
    sp = np.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    d = logfc / sp.replace(0, np.nan)
    res = pd.DataFrame({
        "mean_log2cpm_ctrl": mean_a,
        "mean_log2cpm_case": mean_b,
        "log2FC": logfc,
        "cohens_d": d,
        "t": tstat,
        "pvalue": p,
        "n_ctrl": na,
        "n_case": nb,
    })
    res["fdr"] = bh(res["pvalue"].values)
    res = res.sort_values("pvalue")
    return res

def ssgsea_like(logcpm, gene_sets):
    """Simple ssGSEA-like enrichment: rank genes per sample, compute normalized
    difference of mean rank of set vs background. Returns score per sample.
    Also returns a z-score relative to random sets of the same size (permutation within sample ranks).
    """
    ranks = logcpm.rank(axis=0, method="average")
    n = ranks.shape[0]
    scores = {}
    for name, genes in gene_sets.items():
        g = [x for x in genes if x in ranks.index]
        if len(g) < 3:
            continue
        # mean rank percentile of set minus 0.5
        sc = ranks.loc[g].mean(axis=0) / n - 0.5
        scores[name] = sc
    return pd.DataFrame(scores)

def contrast_scores(scores, a_cols, b_cols):
    rows = []
    for name in scores.columns:
        a = scores.loc[a_cols, name].astype(float)
        b = scores.loc[b_cols, name].astype(float)
        # Welch
        t, p = stats.ttest_ind(b, a, equal_var=False)
        # Mann-Whitney as rank confirmation
        try:
            u, pu = stats.mannwhitneyu(b, a, alternative="two-sided")
        except Exception:
            u, pu = np.nan, np.nan
        # effect: mean difference / pooled sd
        va, vb = a.var(ddof=1), b.var(ddof=1)
        na, nb = len(a), len(b)
        sp = np.sqrt(((na - 1) * va + (nb - 1) * vb) / max(na + nb - 2, 1))
        d = (b.mean() - a.mean()) / sp if sp and np.isfinite(sp) and sp > 0 else np.nan
        rows.append({
            "set": name,
            "n_genes_scored": None,
            "mean_ctrl": a.mean(),
            "mean_case": b.mean(),
            "delta": b.mean() - a.mean(),
            "cohens_d": d,
            "welch_p": p,
            "mannwhitney_p": pu,
            "n_ctrl": na,
            "n_case": nb,
        })
    out = pd.DataFrame(rows)
    out["welch_fdr"] = bh(out["welch_p"].values)
    return out

def parse_groups_gse147507(columns):
    groups = {}
    for c in columns:
        # SeriesN_cell_condition_rep
        parts = c.split("_")
        series = parts[0]
        groups.setdefault(c, {"series": series, "raw": c})
    # explicit contrasts of interest
    contrasts = {
        "NHBE_SARS": (
            ["Series1_NHBE_Mock_1", "Series1_NHBE_Mock_2", "Series1_NHBE_Mock_3"],
            ["Series1_NHBE_SARS-CoV-2_1", "Series1_NHBE_SARS-CoV-2_2", "Series1_NHBE_SARS-CoV-2_3"],
        ),
        "A549_SARS_series2": (
            ["Series2_A549_Mock_1", "Series2_A549_Mock_2", "Series2_A549_Mock_3"],
            ["Series2_A549_SARS-CoV-2_1", "Series2_A549_SARS-CoV-2_2", "Series2_A549_SARS-CoV-2_3"],
        ),
        "A549_SARS_series5": (
            ["Series5_A549_Mock_1", "Series5_A549_Mock_2", "Series5_A549_Mock_3"],
            ["Series5_A549_SARS-CoV-2_1", "Series5_A549_SARS-CoV-2_2", "Series5_A549_SARS-CoV-2_3"],
        ),
        "A549ACE2_SARS_series6": (
            ["Series6_A549-ACE2_Mock_1", "Series6_A549-ACE2_Mock_2", "Series6_A549-ACE2_Mock_3"],
            ["Series6_A549-ACE2_SARS-CoV-2_1", "Series6_A549-ACE2_SARS-CoV-2_2", "Series6_A549-ACE2_SARS-CoV-2_3"],
        ),
        "Calu3_SARS": (
            ["Series7_Calu3_Mock_1", "Series7_Calu3_Mock_2", "Series7_Calu3_Mock_3"],
            ["Series7_Calu3_SARS-CoV-2_1", "Series7_Calu3_SARS-CoV-2_2", "Series7_Calu3_SARS-CoV-2_3"],
        ),
        "A549_RSV_series8": (
            ["Series8_A549_Mock_1", "Series8_A549_Mock_2", "Series8_A549_Mock_3"],
            ["Series8_A549_RSV_1", "Series8_A549_RSV_2", "Series8_A549_RSV_3"],
        ),
        "A549_HPIV3": (
            ["Series8_A549_Mock_1", "Series8_A549_Mock_2", "Series8_A549_Mock_3"],
            ["Series8_A549_HPIV3_1", "Series8_A549_HPIV3_2", "Series8_A549_HPIV3_3"],
        ),
        "NHBE_IAV": (
            ["Series9_NHBE_Mock_1", "Series9_NHBE_Mock_2", "Series9_NHBE_Mock_3", "Series9_NHBE_Mock_4"],
            ["Series9_NHBE_IAV_1", "Series9_NHBE_IAV_2", "Series9_NHBE_IAV_3", "Series9_NHBE_IAV_4"],
        ),
        "NHBE_IFNB_12h": (
            ["Series9_NHBE_Mock_1", "Series9_NHBE_Mock_2", "Series9_NHBE_Mock_3", "Series9_NHBE_Mock_4"],
            ["Series9_NHBE_IFNB_12h_1", "Series9_NHBE_IFNB_12h_2"],
        ),
        "A549ACE2_SARS_series16": (
            ["Series16_A549-ACE2_Mock_1", "Series16_A549-ACE2_Mock_2", "Series16_A549-ACE2_Mock_3"],
            ["Series16_A549-ACE2_SARS-CoV-2_1", "Series16_A549-ACE2_SARS-CoV-2_2", "Series16_A549-ACE2_SARS-CoV-2_3"],
        ),
        "A549ACE2_SARS_vs_Rux": (
            ["Series16_A549-ACE2_SARS-CoV-2_1", "Series16_A549-ACE2_SARS-CoV-2_2", "Series16_A549-ACE2_SARS-CoV-2_3"],
            ["Series16_A549-ACE2_SARS-CoV-2_Rux_1", "Series16_A549-ACE2_SARS-CoV-2_Rux_2", "Series16_A549-ACE2_SARS-CoV-2_Rux_3"],
        ),
        "LungBiopsy_COVID": (
            ["Series15_HealthyLungBiopsy_1", "Series15_HealthyLungBiopsy_2"],
            ["Series15_COVID19Lung_1", "Series15_COVID19Lung_2"],
        ),
    }
    return contrasts

def focus_genes():
    genes = []
    for gset in SETS.values():
        genes.extend(gset)
    # unique preserve
    seen=set(); out=[]
    for g in genes:
        if g not in seen:
            seen.add(g); out.append(g)
    return out

def main():
    print("loading GSE147507")
    counts = load_counts("/app/analysis/data/gse147507/GSE147507_RawReadCounts_Human.tsv.gz")
    print("shape", counts.shape, "libsize median", float(counts.sum(axis=0).median()))
    logcpm, lib = library_size_norm_logcpm(counts)
    contrasts = parse_groups_gse147507(counts.columns)
    # sanity: columns exist
    for name,(a,b) in contrasts.items():
        missing=[c for c in a+b if c not in counts.columns]
        if missing:
            print("MISSING", name, missing)

    focus = focus_genes()
    gene_rows = []
    set_rows = []
    for name,(a,b) in contrasts.items():
        de = welch_de(logcpm, a, b)
        de.to_csv(OUT / f"de_gse147507_{name}.csv")
        sub = de.reindex([g for g in focus if g in de.index])
        for g, r in sub.iterrows():
            gene_rows.append({
                "contrast": name,
                "gene": g,
                "log2FC": r["log2FC"],
                "cohens_d": r["cohens_d"],
                "pvalue": r["pvalue"],
                "fdr_within_contrast_allgenes": r["fdr"],
                "mean_log2cpm_ctrl": r["mean_log2cpm_ctrl"],
                "mean_log2cpm_case": r["mean_log2cpm_case"],
            })
        scores = ssgsea_like(logcpm[a+b], SETS)
        sc = contrast_scores(scores, a, b)
        sc.insert(0, "contrast", name)
        # add n genes
        for i, row in sc.iterrows():
            g = [x for x in SETS[row["set"]] if x in logcpm.index]
            sc.loc[i, "n_genes_present"] = len(g)
        set_rows.append(sc)
        # also print PARP1 line
        if "PARP1" in de.index:
            r = de.loc["PARP1"]
            print(f"PARP1 {name}: log2FC={r['log2FC']:.3f} d={r['cohens_d']:.3f} p={r['pvalue']:.3g} fdr={r['fdr']:.3g} means {r['mean_log2cpm_ctrl']:.2f}->{r['mean_log2cpm_case']:.2f}")
        else:
            print("PARP1 missing from filtered DE", name)

    genes_df = pd.DataFrame(gene_rows)
    genes_df.to_csv(OUT / "gse147507_focus_genes.csv", index=False)
    sets_df = pd.concat(set_rows, ignore_index=True)
    sets_df.to_csv(OUT / "gse147507_pathway_scores.csv", index=False)

    # patient cohort
    print("\nloading GSE157103")
    # metadata from series matrix
    meta = parse_gse157103_meta("/app/analysis/data/gse157103/GSE157103_series_matrix.txt.gz")
    meta.to_csv(OUT / "gse157103_meta.csv", index=False)
    print(meta["group"].value_counts().to_string())
    print("icu among covid", meta.loc[meta.disease=="COVID-19","icu"].value_counts().to_string())

    tpm = pd.read_csv("/app/analysis/data/gse157103/GSE157103_genes.tpm.tsv.gz", sep="\t", compression="gzip")
    # symbol column
    symcol = tpm.columns[0]
    tpm[symcol] = tpm[symcol].astype(str).str.replace('"','', regex=False)
    tpm = tpm.set_index(symcol)
    tpm = tpm.apply(pd.to_numeric, errors="coerce")
    if tpm.index.duplicated().any():
        tpm["_tot"]=tpm.sum(axis=1)
        tpm=tpm.sort_values("_tot", ascending=False)
        tpm=tpm[~tpm.index.duplicated(keep="first")].drop(columns="_tot")
    logtpm = np.log2(tpm + 1)
    # align samples: meta sample ids C1.. and NC
    print("tpm cols", list(logtpm.columns[:5]), "...", logtpm.shape)

    # map description ids
    # meta has sample_code like C1, NC1 from title or description
    idmap = meta.set_index("code")
    common = [c for c in logtpm.columns if c in set(idmap.index)]
    print("common samples", len(common), "of", logtpm.shape[1])
    logtpm = logtpm[common]
    idmap = idmap.loc[common]

    def cols_where(mask):
        return list(idmap.index[mask])

    covid = idmap["disease"].str.contains("COVID", case=False)
    non = ~covid
    icu = idmap["icu"].str.lower().eq("yes")
    nonicu = idmap["icu"].str.lower().eq("no")
    contrasts2 = {
        "COVID_vs_nonCOVID": (cols_where(non), cols_where(covid)),
        "COVID_ICU_vs_nonICU": (cols_where(covid & nonicu), cols_where(covid & icu)),
        "ICU_vs_nonCOVID": (cols_where(non), cols_where(covid & icu)),
    }
    gene_rows2=[]
    set_rows2=[]
    for name,(a,b) in contrasts2.items():
        print(name, "n", len(a), len(b))
        de = welch_de(logtpm, a, b, min_mean_count=0.5)
        # for TPM the filter threshold is on log2(tpm+1); min_mean_count=0.5 means log2(1.5)
        de.to_csv(OUT / f"de_gse157103_{name}.csv")
        if "PARP1" in de.index:
            r=de.loc["PARP1"]
            print(f"PARP1 {name}: log2FC={r['log2FC']:.3f} d={r['cohens_d']:.3f} p={r['pvalue']:.3g} fdr={r['fdr']:.3g}")
        sub = de.reindex([g for g in focus if g in de.index])
        for g,r in sub.iterrows():
            gene_rows2.append({"contrast":name,"gene":g,"log2FC":r["log2FC"],"cohens_d":r["cohens_d"],"pvalue":r["pvalue"],"fdr":r["fdr"],
                               "mean_ctrl":r["mean_log2cpm_ctrl"],"mean_case":r["mean_log2cpm_case"]})
        scores = ssgsea_like(logtpm[a+b], SETS)
        sc = contrast_scores(scores, a, b)
        sc.insert(0,"contrast",name)
        set_rows2.append(sc)

    pd.DataFrame(gene_rows2).to_csv(OUT/"gse157103_focus_genes.csv", index=False)
    sets2=pd.concat(set_rows2, ignore_index=True)
    sets2.to_csv(OUT/"gse157103_pathway_scores.csv", index=False)

    # severity correlation within COVID: hospital-free days, sofa, crp, ferritin if numeric
    print("\nseverity correlations within COVID for PARP1 and sets")
    covid_ids = cols_where(covid)
    num_cols = ["sofa","apacheii","crp","ferritin","hospital_free_days","ventilator_free_days","charlson","age"]
    # build numeric frame
    num = idmap.loc[covid_ids, [c for c in num_cols if c in idmap.columns]].apply(pd.to_numeric, errors="coerce")
    scores_all = ssgsea_like(logtpm[covid_ids], SETS)
    corr_rows=[]
    expr = logtpm.loc[[g for g in ["PARP1","PARP2","PARG","AIFM1","ZBP1","IFIT1","IL6","MX1","ISG15","CXCL10"] if g in logtpm.index], covid_ids].T
    for feat in num.columns:
        y = num[feat]
        for g in expr.columns:
            x = expr[g]
            m = x.notna() & y.notna()
            if m.sum()<15:
                continue
            rho,p = stats.spearmanr(x[m], y[m])
            corr_rows.append({"feature":feat,"measure":g,"n":int(m.sum()),"spearman":rho,"p":p})
        for sname in scores_all.columns:
            x = scores_all.loc[covid_ids, sname]
            m = x.notna() & y.notna()
            if m.sum()<15: continue
            rho,p = stats.spearmanr(x[m], y[m])
            corr_rows.append({"feature":feat,"measure":"set:"+sname,"n":int(m.sum()),"spearman":rho,"p":p})
    corr=pd.DataFrame(corr_rows)
    if len(corr):
        corr["fdr"]=bh(corr["p"].values)
        corr.to_csv(OUT/"gse157103_severity_spearman.csv", index=False)
        # print key
        key=corr[corr.measure.isin(["PARP1","set:parthanatos","set:ISG_antiviral","set:inflammatory","set:PARP_writers","set:apoptosis","set:necroptosis"])]
        print(key.sort_values("p").head(40).to_string(index=False))

    print("\nDONE")
    # compact summary json
    summary = {
        "gse147507_genes": int(counts.shape[0]),
        "gse147507_samples": int(counts.shape[1]),
        "gse157103_genes": int(logtpm.shape[0]),
        "gse157103_samples": int(logtpm.shape[1]),
    }
    (OUT/"summary_counts.json").write_text(json.dumps(summary, indent=2))

def parse_gse157103_meta(path):
    # series matrix is tab separated, sample fields are repeated across samples
    rows={}
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if not line.startswith("!Sample_"):
                continue
            parts=line.rstrip("\n").split("\t")
            key=parts[0]
            vals=[p.strip().strip('"') for p in parts[1:]]
            rows.setdefault(key, [])
            # some keys repeat (characteristics). store list of lists
            rows[key].append(vals)
    n=len(rows["!Sample_geo_accession"][0])
    titles=rows["!Sample_title"][0]
    acc=rows["!Sample_geo_accession"][0]
    # characteristics are multiple lines
    chars=rows.get("!Sample_characteristics_ch1", [])
    # descriptions: first description line is often C1, C2 codes
    desc=rows.get("!Sample_description", [])
    codes=desc[0] if desc else [""]*n
    records=[]
    for i in range(n):
        rec={"gsm":acc[i], "title":titles[i], "code":codes[i]}
        for line in chars:
            if i>=len(line):
                continue
            item=line[i]
            if ":" in item:
                k,v=item.split(":",1)
                rec[k.strip().lower()]=v.strip()
        records.append(rec)
    meta=pd.DataFrame(records)
    # normalize
    # disease state
    if "disease state" in meta.columns:
        meta["disease"]=meta["disease state"]
    else:
        meta["disease"]=meta["title"].map(lambda t: "COVID-19" if str(t).startswith("COVID") else "non-COVID")
    # code from title if description isn't C#
    def infer_code(row):
        c=str(row["code"])
        if c.startswith("C") or c.startswith("NC"):
            return c
        return c
    meta["code"]=meta.apply(infer_code, axis=1)
    # numeric helpers
    def numcol(src, dest):
        if src in meta.columns:
            meta[dest]=pd.to_numeric(meta[src].replace({"unknown":np.nan,":":np.nan,"":np.nan}), errors="coerce")
    numcol("age (years)","age")
    numcol("apacheii","apacheii")
    numcol("charlson score","charlson")
    numcol("sofa","sofa")
    numcol("crp (mg/l)","crp")
    numcol("ferritin (ng/ml)","ferritin")
    numcol("ventilator-free days","ventilator_free_days")
    # hospital free has a long key
    hkey=[c for c in meta.columns if "hospital-free" in c]
    if hkey:
        meta["hospital_free_days"]=pd.to_numeric(meta[hkey[0]].replace({"unknown":np.nan}), errors="coerce")
    meta["group"]=np.where(meta["disease"].astype(str).str.contains("COVID", case=False), "COVID", "nonCOVID")
    return meta

if __name__=="__main__":
    main()
