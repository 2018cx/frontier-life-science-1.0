"""Bulk brain transcriptome analysis of MAPT in Alzheimer's disease.
Datasets (GEO, human post-mortem brain):
  GSE5281  Affymetrix U133 Plus 2.0, 6 brain regions, AD vs normal (Liang et al. 2007)
  GSE122063 Agilent, frontal + temporal cortex, AD vs vascular dementia vs control
  GSE104687 RNA-seq FPKM, ROSMAP/ACT 'Aging, Dementia and TBI' cohort: Braak 0-6, dementia, TBI, 4 regions
Questions:
  (1) Is MAPT mRNA changed in AD tissue vs control, consistently across regions/datasets?
  (2) Does MAPT track tau pathology (Braak stage) or dementia status or generic neuronal loss?
  (3) Is the change specific to AD relative to another neurodegenerative cause (vascular dementia)?
"""
import gzip, numpy as np, pandas as pd, sys
sys.path.insert(0, "/app/analysis")
from geo import read_series_matrix, fit_genes, design
from scipy import stats

NEURON = ["SYT1", "SNAP25", "RBFOX3", "STMN2", "NEFL", "NEFM", "SLC17A7", "GAD1", "GAD2", "GRIN1", "DLG4", "UNC13A", "NRGN", "SYN1", "CAMK2A", "SYP", "RAB3A", "SYN2"]
ASTRO = ["GFAP", "AQP4", "ALDH1L1", "SLC1A2"]
MICRO = ["CD68", "AIF1", "CSF1R", "P2RY12", "TREM2", "ITGAM", "C1QA"]
OLIGO = ["MBP", "PLP1", "MOG", "MOBP"]
FOCUS = ["MAPT", "APP", "APOE", "CLU", "TREM2", "PDE5A", "PDE4B", "PDE1B", "GUCY1A2", "PRKG1"] + NEURON + ASTRO + MICRO + OLIGO

def load_platform(path, sym_col):
    lines = open(path, errors="replace").read().split("\n")
    i = lines.index("!platform_table_begin")
    header = lines[i + 1].split("\t")
    rows = [l.split("\t") for l in lines[i + 2:] if l and not l.startswith("!")]
    df = pd.DataFrame(rows, columns=header)
    return pd.DataFrame({"ID": df["ID"].astype(str), "Gene symbol": df[sym_col].astype(str)})

def collapse(expr, plat):
    e = expr.copy(); e.index = e.index.astype(str)
    m = plat.dropna().copy()
    m = m[~m["Gene symbol"].isin(["", "---", "nan"])]
    m["Gene symbol"] = m["Gene symbol"].str.split("///").str[0].str.strip()
    e = e.loc[e.index.isin(m["ID"])]
    mg = m.merge(e.reset_index().rename(columns={"index": "ID"}), on="ID")
    mg["__m"] = mg.drop(columns=["ID", "Gene symbol"]).mean(axis=1)
    mg = mg.sort_values("__m", ascending=False).drop_duplicates("Gene symbol")
    return mg.drop(columns=["ID", "__m"]).set_index("Gene symbol")

def neuron_index(expr):
    g = [x for x in NEURON if x in expr.index]
    z = expr.loc[g].apply(lambda r: (r - r.mean()) / r.std(), axis=1)
    return z.mean(axis=0), g

def effects(expr, sample, covars, variable, log_transform=False, clusters=None):
    X, names = design(sample, covars + [variable], categorical=[variable])
    j = [k for k, n in enumerate(names) if n.startswith(variable + "=")][0]
    Y = np.log2(expr.loc[:, sample.index].T.values + 1) if log_transform else expr.loc[:, sample.index].T.values
    sd = Y.std(0); keep = sd > 0; Y = Y[:, keep]; expr = expr[keep]
    Y = (Y - Y.mean(0)) / Y.std(0)  # standardize genes so betas are comparable
    fit = fit_genes(Y, X, clusters)
    out = pd.DataFrame({"gene": expr.index, "beta": fit["beta"][j], "t": fit["t"][j], "n": fit["n"]})
    out["p"] = 2 * stats.t.sf(np.abs(out["t"]), fit["n"] - X.shape[1])
    out["rank_pct_of_all_genes"] = out["t"].rank(pct=True) * 100
    return out.set_index("gene"), names

def show(tab, label):
    f = tab.loc[[g for g in FOCUS if g in tab.index]]
    print(f"\n[{label}] standardized effect of the tested variable (beta, t, percentile of t among all genes)")
    cols=[c for c in ["beta", "beta_braak", "beta_neuron_index", "t", "p", "pct", "rank_pct_of_all_genes"] if c in f.columns]
    print(f[cols].round(3).to_string())

# ---------------- GSE5281 ----------------
def run_gse5281():
    expr, sample = read_series_matrix("/app/data/raw/GSE5281_series_matrix.txt.gz")
    plat = load_platform("/app/data/raw/GPL570_platform.txt", "Gene Symbol")
    g = collapse(expr, plat)
    g = np.log2(g + 1)
    sample["region"] = sample["ch_organ_region"].str.lower().str.replace("singulate", "cingulate")
    sample["disease"] = sample["ch_disease_state"].str.lower().str.contains("alzheimer").map({True: "AD", False: "normal"})
    sample["sex"] = sample["ch_sex"].str.lower()
    sample["age"] = pd.to_numeric(sample["ch_age"].str.extract(r"(\d+)")[0], errors="coerce")
    print("GSE5281 age missing:", int(sample["age"].isna().sum()), "cell types:", sample["ch_cell_type"].value_counts().to_dict())
    print("GSE5281 regions:", sample["region"].value_counts().to_dict())
    print("GSE5281 disease:", sample["disease"].value_counts().to_dict())
    res = []
    for reg, sub in sample.groupby("region"):
        if sub["disease"].nunique() < 2: continue
        sub = sub[sub["age"].notna()]
        tab, names = effects(g, sub, ["age"], "disease")
        for gene in ["MAPT"] + NEURON + ASTRO + MICRO + OLIGO:
            if gene in tab.index:
                res.append({"region": reg, "gene": gene, "n_AD": (sub["disease"] == "AD").sum(), "n_ctrl": (sub["disease"] == "normal").sum(),
                            "beta_AD": tab.loc[gene, "beta"], "t": tab.loc[gene, "t"], "p": tab.loc[gene, "p"], "pct": tab.loc[gene, "rank_pct_of_all_genes"]})
        if reg in ("hippocampus", "entorhinal cortex", "superior frontal gyrus"):
            show(tab, f"GSE5281 {reg}: AD vs normal, adjusted for age, sex")
    r = pd.DataFrame(res)
    r.to_csv("/app/analysis/tables/GSE5281_AD_vs_normal_by_region.csv", index=False)
    piv = r.pivot(index="gene", columns="region", values="beta_AD")
    print("\nGSE5281 AD-vs-normal standardized beta by region:")
    print(piv.round(2).to_string())
    # Pooled: region fixed effects, covariates, and the neuronal index as an extra covariate
    sample["age"] = pd.to_numeric(sample["age"], errors="coerce")
    ok = sample["age"].notna()
    tab, _ = effects(g, sample[ok], ["age", "region"], "disease")
    show(tab, "GSE5281 pooled (region fixed effects): AD vs normal")
    ni, used = neuron_index(g)
    sample["neuron_index"] = ni.reindex(sample.index).values
    tab2, _ = effects(g, sample[ok], ["age", "region", "neuron_index"], "disease")
    show(tab2, "GSE5281 pooled: AD vs normal ADJUSTED FOR pan-neuronal expression index (tests residual AD-specific shift)")
    tab3, _ = effects(g, sample[ok], ["age", "region"], "neuron_index")
    show(tab3, "GSE5281 pooled: association with the pan-neuronal index (what generic neuronal loss looks like)")
    return r, tab, tab2

# ---------------- GSE122063 ----------------
def run_gse122063():
    expr, sample = read_series_matrix("/app/data/raw/GSE122063_series_matrix.txt.gz")
    plat = load_platform("/app/data/raw/GPL16699_platform.txt", "GENE_SYMBOL")
    g = collapse(expr, plat)
    g = np.log2(g.clip(lower=1) + 1)
    sample["dx"] = sample["ch_patient_diagnosis"].map({"Alzheimer's disease": "AD", "Control": "Control", "Vascular dementia": "VaD"}).fillna(sample["ch_patient_diagnosis"])
    sample["region"] = sample["ch_brain_region"]
    sample["subject"] = sample["ch_subject_id"]
    print("\nGSE122063 diagnosis:", sample["dx"].value_counts().to_dict(), "regions:", sample["region"].value_counts().to_dict())
    res = []
    for reg, sub in sample.groupby("region"):
        # average technical replicates per subject
        gs = g[sub.index].T.groupby(sub["subject"].values).mean().T
        ss = sub.groupby("subject").first()
        assert list(gs.columns) == list(ss.index)
        gs.columns = ss.index
        for contrast, keep in [("AD_vs_Control", ["AD", "Control"]), ("VaD_vs_Control", ["VaD", "Control"])]:
            s2 = ss[ss["dx"].isin(keep)].copy(); s2["dx"] = s2["dx"].astype(str)
            tab, names = effects(gs[s2.index], s2, [], "dx")
            for gene in ["MAPT"] + NEURON + ASTRO + MICRO + OLIGO + ["APP", "APOE"]:
                if gene in tab.index:
                    res.append({"region": reg, "contrast": contrast, "gene": gene, "beta": tab.loc[gene, "beta"], "t": tab.loc[gene, "t"], "p": tab.loc[gene, "p"], "pct": tab.loc[gene, "rank_pct_of_all_genes"], "n": len(s2)})
            if reg == "temporal cortex":
                show(tab, f"GSE122063 {reg}: {contrast}")
    r = pd.DataFrame(res); r.to_csv("/app/analysis/tables/GSE122063_VaD_AD_vs_control.csv", index=False)
    print("\nGSE122063 standardized beta:")
    print(r.pivot(index="gene", columns=["region", "contrast"], values="beta").round(2).to_string())
    return r

# ---------------- GSE104687 ----------------
def run_gse104687():
    fp = pd.read_csv("/app/data/raw/GSE104687_RIN_corrected_FPKM.csv.gz", index_col=0)
    _, sample = read_series_matrix("/app/data/raw/GSE104687_series_matrix.txt.gz")
    sample = sample.set_index("description")
    sample = sample.loc[[c for c in fp.columns if c in sample.index]]
    fp = fp[sample.index]
    print("\nGSE104687 FPKM matrix:", fp.shape, "value range %.2f-%.2f" % (fp.values.min(), fp.values.max()))
    g = fp if fp.values.max() < 30 else np.log2(fp + 1)
    sample["braak"] = pd.to_numeric(sample["ch_braak"], errors="coerce")
    sample["dem"] = sample["ch_act_demented"].map({"Dementia": "Dementia", "No Dementia": "NoDementia"})
    sample["tbi"] = sample["ch_ever_tbi_w_loc"]
    sample["sex"] = sample["ch_sex"]
    def _age(a):
        if a == "100+": return 102.0
        if "-" in a: lo, hi = a.split("-"); return (float(lo) + float(hi)) / 2
        return float(a)
    sample["age"] = sample["ch_age_at_death"].map(_age)
    sample["rin"] = pd.to_numeric(sample["ch_rin"], errors="coerce")
    sample["region"] = sample["ch_brain_region"]
    print("regions:", sample["region"].value_counts().to_dict(), "| dementia:", sample["dem"].value_counts().to_dict())
    print("Braak by dementia:\n", pd.crosstab(sample["braak"], sample["dem"]))
    res = []
    for reg, sub in sample.groupby("region"):
        sub = sub.dropna(subset=["braak", "rin"])
        Y = g[sub.index].T.values
        sd = Y.std(0); g = g[sd > 0]; Y = Y[:, sd > 0]
        X, names = design(sub, ["age", "sex", "rin"], [])
        Xb = np.column_stack([X, sub["braak"].values])
        Yz = (Y - Y.mean(0)) / Y.std(0)
        fit = fit_genes(Yz, Xb, clusters=sub["ch_donor_name"].values)
        tb = fit["t"][-1]; beta = fit["beta"][-1]
        p = 2 * stats.t.sf(np.abs(tb), len(sub) - Xb.shape[1])
        pct = stats.rankdata(tb) / len(tb) * 100
        tab = pd.DataFrame({"gene": g.index, "beta_braak": beta, "t": tb, "p": p, "pct": pct}).set_index("gene")
        for gene in ["MAPT"] + NEURON + ASTRO + MICRO + OLIGO + ["APP", "APOE"]:
            if gene in tab.index:
                res.append({"region": reg, "gene": gene, "n": len(sub), "beta_braak": tab.loc[gene, "beta_braak"], "t": tab.loc[gene, "t"], "p": tab.loc[gene, "p"], "pct": tab.loc[gene, "pct"]})
        if reg == "pcx":
            show(tab.rename(columns={"beta": "beta_braak"}), "GSE104687 parietal cortex: Braak-stage slope (cluster-robust by donor)")
        # dementia status, with and without Braak
        for adj in [[], ["braak"]]:
            cov = ["age", "sex", "rin"] + adj
            Xd, nd = design(sub, cov, [])
            d = (sub["dem"] == "Dementia").astype(float).values
            Xd = np.column_stack([Xd, d])
            fd = fit_genes(Yz, Xd, clusters=sub["ch_donor_name"].values)
            td = fd["t"][-1]; pd_ = 2 * stats.t.sf(np.abs(td), len(sub) - Xd.shape[1])
            for gene in ["MAPT", "SYT1", "RBFOX3", "GFAP"]:
                if gene in g.index:
                    k = list(g.index).index(gene)
                    res.append({"region": reg, "gene": gene, "n": len(sub), "model": "dementia" + ("_adj_braak" if adj else ""), "beta": fd["beta"][-1][k], "t": td[k], "p": pd_[k]})
    r = pd.DataFrame(res); r.to_csv("/app/analysis/tables/GSE104687_braak_dementia_effects.csv", index=False)
    rb = r[r.get("model").isna()] if "model" in r else r
    print("\nGSE104687 Braak-stage slope (standardized beta per Braak stage, cluster-robust t) by region:")
    print(rb.pivot(index="gene", columns="region", values="beta_braak").round(3).to_string())
    print(rb.pivot(index="gene", columns="region", values="t").round(2).to_string())
    if "model" in r:
        rd = r[r["model"].notna()]
        print("\nGSE104687 dementia effect before / after adjusting for Braak:")
        print(rd[rd["gene"].isin(["MAPT", "SYT1", "GFAP"])].pivot_table(index=["gene", "model"], columns="region", values="beta").round(3).to_string())
        print(rd[rd["gene"].isin(["MAPT", "SYT1", "GFAP"])].pivot_table(index=["gene", "model"], columns="region", values="t").round(2).to_string())
    # pooled Braak model across regions with region fixed effects + donor clustering, plus neuron index adjustment
    sub = sample.dropna(subset=["braak", "rin"])
    Y = g[sub.index].T.values; sd = Y.std(0); g = g[sd > 0]; Y = Y[:, sd > 0]; Yz = (Y - Y.mean(0)) / Y.std(0)
    ni, used = neuron_index(g); sub = sub.copy(); sub["neuron_index"] = ni.reindex(sub.index).values
    X, names = design(sub, ["age", "sex", "rin", "region"], [])
    Xb = np.column_stack([X, sub["braak"].values, sub["neuron_index"].values])
    fit = fit_genes(Yz, Xb, clusters=sub["ch_donor_name"].values)
    tb = fit["t"][-2]; pct = stats.rankdata(tb) / len(tb) * 100
    tab = pd.DataFrame({"gene": g.index, "beta_braak": fit["beta"][-2], "t": tb, "pct": pct, "beta_neuron_index": fit["beta"][-1]}).set_index("gene")
    tab.to_csv("/app/analysis/tables/GSE104687_pooled_braak_adj_neuron_index.csv")
    show(tab.rename(columns={"pct": "rank_pct_of_all_genes"}), "GSE104687 POOLED (4 regions, region FE, donor-clustered): Braak slope ADJUSTED for pan-neuronal index")
    print("\nMAPT percentile among all genes by Braak t (pooled):", round(float(tab.loc["MAPT", "pct"]), 1))
    print("\nTop 25 genes by Braak t (pooled, adjusted for neuronal index):")
    print(tab.sort_values("t", ascending=False).head(25)[["beta_braak", "t", "pct"]].round(3).to_string())
    print("\nBottom 15 genes by Braak t:")
    print(tab.sort_values("t").head(15)[["beta_braak", "t", "pct"]].round(3).to_string())
    return r

if __name__ == "__main__":
    which = sys.argv[1:] or ["5281", "122063", "104687"]
    if "5281" in which: run_gse5281()
    if "122063" in which: run_gse122063()
    if "104687" in which: run_gse104687()
