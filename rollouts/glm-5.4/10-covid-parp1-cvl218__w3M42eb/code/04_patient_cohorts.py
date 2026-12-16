"""Patient cohorts: GSE157103 (whole blood, 100 COVID-19 vs 26 non-COVID critically/non-critically ill
controls, with severity scores) and GSE152418 (PBMC, independent replication with severity)."""
import warnings
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from common import GENE_SETS, BLOOD_CELL_MARKERS, cpm_log, competitive_test, parse_gsm
warnings.filterwarnings("ignore")
RAW = "/app/data/raw/geo/"
TAB = "/app/analysis/tables/"

def deseq(counts, meta, contrast, label, min_samples=10):
    import os
    if os.path.exists(TAB + f"DE_{label}.tsv"):   # reuse a finished contrast
        return pd.read_csv(TAB + f"DE_{label}.tsv", sep="\t", index_col=0)
    sub = counts[(counts >= 10).sum(axis=1) >= min_samples]
    dds = DeseqDataSet(counts=sub.T.astype(int), metadata=meta, design="~condition",
                       refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition"] + list(contrast), quiet=True)
    st.summary()
    res = st.results_df.copy()
    res.to_csv(TAB + f"DE_{label}.tsv", sep="\t")
    print(f"{label}: genes tested {len(res)}, padj<0.05 {int((res.padj < 0.05).sum())}")
    return res

def module_table(expr_log, group, label):
    rows = []
    for gs, genes in GENE_SETS.items():
        r = competitive_test(expr_log, genes, group)
        r.update(gene_set=gs, cohort=label)
        rows.append(r)
    return pd.DataFrame(rows)

def composition_adjusted(expr_log, group, genes, label, extra_cov=None):
    """Does the module difference survive adjustment for leucocyte composition markers?"""
    sc, used = [], []
    for ct, mk in BLOOD_CELL_MARKERS.items():
        s, _ = __import__("common").module_score(expr_log, mk)
        sc.append(s.rename(ct))
    comp = pd.concat(sc, axis=1)
    score, _ = __import__("common").module_score(expr_log, genes)
    d = pd.DataFrame({"score": score, "covid": group.astype(int)}, index=expr_log.columns).join(comp)
    if extra_cov is not None:
        d[extra_cov.name] = extra_cov
    f0 = smf.ols("score ~ covid", d).fit()
    cols = [c for c in comp.columns]
    cov = "" if extra_cov is None else f" + {extra_cov.name}"
    f1 = smf.ols("score ~ covid + " + " + ".join(cols) + cov, d).fit()
    return dict(cohort=label, beta_unadj=f0.params["covid"], p_unadj=f0.pvalues["covid"],
                beta_adj=f1.params["covid"], p_adj=f1.pvalues["covid"], r2_adj=f1.rsquared)

# ------------------------------------------------------------------ GSE157103
meta157 = parse_gsm(RAW + "GSE157103_gsm.txt")
c = pd.read_csv(RAW + "GSE157103_genes.ec.tsv.gz", sep="\t", index_col=0)
c.columns = c.columns.str.strip('"')
meta157 = meta157[~meta157.index.duplicated()]
# positional mapping C<k> <-> COVID_<k>, NC<k> <-> NONCOVID_<k> (verified in trajectory)
ext = meta157["title"].str.extract(r"^(NONCOVID|COVID)_(\d+)")
meta157["col"] = [("NC" if a == "NONCOVID" else "C") + str(int(b)) for a, b in ext.values]
meta157 = meta157.set_index("col")
meta157 = meta157.loc[[x for x in c.columns if x in meta157.index]]
c = c[meta157.index]
assert len(c.columns) == 126, len(c.columns)
for k in ["age (years)", "apacheii", "sofa", "crp (mg/l)", "ferritin (ng/ml)", "ddimer (mg/l_feu)",
          "procalcitonin (ng/ml)", "lactate (mmol/l)", "ventilator-free days"]:
    meta157[k] = pd.to_numeric(meta157[k], errors="coerce")
meta157["icu_bin"] = meta157["icu"].map({"yes": 1, "no": 0})
print("GSE157103 design:", meta157["disease state"].value_counts().to_dict())
print("COVID icu:", meta157.loc[meta157["disease state"] == "COVID-19", "icu"].value_counts().to_dict())

c157 = c.groupby(level=0).max()           # sum duplicated symbols (few)
lcpm = cpm_log(c157.astype(float))
is_covid = (meta157["disease state"] == "COVID-19")
m157 = pd.DataFrame({"condition": np.where(is_covid, "COVID", "nonCOVID")}, index=c.columns)
res157 = deseq(c157, m157, ("COVID", "nonCOVID"), "GSE157103_COVID_vs_nonCOVID", min_samples=20)
mt157 = module_table(lcpm, is_covid.values, "GSE157103 whole blood")

# within COVID-19: ICU vs non-ICU
covid_cols = m157.index[m157.condition == "COVID"]
icu = meta157.loc[covid_cols, "icu_bin"].astype(int)
m_icu = pd.DataFrame({"condition": np.where(icu == 1, "ICU", "nonICU")}, index=covid_cols)
res_icu = deseq(c157[covid_cols], m_icu, ("ICU", "nonICU"), "GSE157103_ICU_vs_nonICU", min_samples=10)
mt_icu = module_table(lcpm[covid_cols], (icu == 1).values, "GSE157103 COVID ICU")

# correlation with severity scores among COVID samples (Spearman)
def gene_score(expr, genes):
    s, _ = __import__("common").module_score(expr, genes)
    return s
corr_rows = []
parp1 = lcpm.loc["PARP1"]
sets_expr = {k: gene_score(lcpm, v) for k, v in GENE_SETS.items()}
sets_expr["PARP1 (gene)"] = parp1
for sc_name in ["sofa", "apacheii", "crp (mg/l)", "ferritin (ng/ml)", "ddimer (mg/l_feu)", "procalcitonin (ng/ml)"]:
    x = meta157.loc[covid_cols, sc_name]
    ok = x.notna()
    for k, s in sets_expr.items():
        rho, p = stats.spearmanr(x[ok], s[covid_cols][ok])
        corr_rows.append(dict(score=sc_name, n=int(ok.sum()), expr=k, rho=rho, p=p))
corr157 = pd.DataFrame(corr_rows)
corr157.to_csv(TAB + "GSE157103_severity_correlations.csv", index=False)
# PARP1 vs innate/inflammation modules within COVID and in all samples
part_rows = []
for subset, cols in [("COVID only", covid_cols), ("all samples", c.columns)]:
    for k in ["innate_sensing_IFN", "inflammasome_pyroptosis", "parthanatos", "NFkB_cytokines", "PARP1_repair_partners", "housekeeping"]:
        rho, p = stats.spearmanr(parp1[cols], sets_expr[k][cols])
        part_rows.append(dict(subset=subset, module=k, n=len(cols), rho=rho, p=p))
part157 = pd.DataFrame(part_rows)
part157.to_csv(TAB + "GSE157103_PARP1_correlations.csv", index=False)
adj = pd.DataFrame([composition_adjusted(lcpm, is_covid.values, g, "GSE157103 " + k)
                    for k, g in GENE_SETS.items()])
adj.to_csv(TAB + "GSE157103_composition_adjusted.csv", index=False)

# ------------------------------------------------------------------ GSE152418
hgnc = pd.read_csv("/app/data/raw/annot/hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], low_memory=False)
ens2sym = dict(zip(hgnc.ensembl_gene_id.dropna(), hgnc.symbol[hgnc.ensembl_gene_id.notna()]))
meta152 = parse_gsm(RAW + "GSE152418_gsm.txt")
c152 = pd.read_csv(RAW + "GSE152418_p20047_Study1_RawCounts.txt.gz", sep="\t", index_col=0)
meta152["col"] = meta152["title"].str.replace(": ", "_", regex=False)
c152.columns = [x.strip('"') for x in c152.columns]
missing = [x for x in c152.columns if x not in set(meta152["col"])]
print("GSE152418 unmatched columns:", missing)
c152 = c152[[x for x in c152.columns if x in set(meta152["col"])]]
meta152 = meta152.set_index("col").loc[c152.columns]
c152.index = [ens2sym.get(x, x) for x in c152.index]
c152 = c152[~c152.index.str.startswith("ENSG")]
c152 = c152.groupby(level=0).max()
l152 = cpm_log(c152.astype(float))
state = meta152["disease state"]
m152 = pd.DataFrame({"condition": state.values}, index=c152.columns)
keep = state.isin(["COVID-19", "Healthy"])
km = keep.values
res152 = deseq(c152.loc[:, km], m152.loc[km], ("COVID-19", "Healthy"), "GSE152418_COVID_vs_Healthy", min_samples=6)
mt152 = module_table(l152.loc[:, km], (state[km] == "COVID-19").values, "GSE152418 PBMC")
sev = meta152["severity"]
sev_rows = []
for k in ["PARP1", "PAR_machinery", "innate_sensing_IFN", "inflammasome_pyroptosis", "housekeeping"]:
    s = l152.loc["PARP1"] if k == "PARP1" else gene_score(l152, GENE_SETS[k])
    g = [s[sev == x].values for x in ["Healthy", "Moderate", "Severe", "ICU"]]
    kw = stats.kruskal(*g[:4])
    rho, p = stats.spearmanr(sev.map({"Healthy": 0, "Moderate": 1, "Severe": 2, "ICU": 3, "Convalescent": np.nan}), s, nan_policy="omit")
    sev_rows.append(dict(gene_set=k, healthy=np.mean(g[0]), moderate=np.mean(g[1]), severe=np.mean(g[2]), ICU=np.mean(g[3]),
                         kruskal_p=kw.pvalue, spearman_rho_vs_severity=rho, spearman_p=p))
sev152 = pd.DataFrame(sev_rows)
sev152.to_csv(TAB + "GSE152418_severity.csv", index=False)
adj152 = pd.DataFrame([composition_adjusted(l152.loc[:, km], (state[km] == "COVID-19").values, g, "GSE152418 " + k)
                       for k, g in GENE_SETS.items()])
adj152.to_csv(TAB + "GSE152418_composition_adjusted.csv", index=False)

modules = pd.concat([mt157, mt_icu, mt152])
modules.to_csv(TAB + "modules_patient_cohorts.csv", index=False)
key = ["PARP1", "PARP2", "PARP3", "HPF1", "PARG", "XRCC1", "AIFM1", "MIF", "RIPK1", "RIPK3", "MLKL",
       "NLRP3", "CASP1", "GSDMD", "IL1B", "DDX58", "IFIH1", "IFNB1", "ISG15", "MX1", "IL6", "TNF", "CXCL8", "CXCL10"]
rows = []
for g in key:
    for lab, r in [("GSE157103 COVID_vs_nonCOVID", res157), ("GSE157103 ICU_vs_nonICU", res_icu), ("GSE152418 COVID_vs_Healthy", res152)]:
        if g in r.index:
            rows.append(dict(gene=g, contrast=lab, baseMean=r.loc[g, "baseMean"], log2FC=r.loc[g, "log2FoldChange"],
                             pvalue=r.loc[g, "pvalue"], padj=r.loc[g, "padj"]))
kg = pd.DataFrame(rows); kg.to_csv(TAB + "keygenes_patient_cohorts.csv", index=False)

pd.set_option("display.width", 200)
print(modules.pivot(index="gene_set", columns="cohort", values="cohens_d").round(2))
print(modules.pivot(index="gene_set", columns="cohort", values="p_perm"))
print(kg.pivot(index="gene", columns="contrast", values="log2FC").round(2))
print(kg.pivot(index="gene", columns="contrast", values="padj").round(3))
print("composition-adjusted 157103\n", adj.round(4))
print("composition-adjusted 152418\n", adj152.round(4))
print(corr157.pivot(index="expr", columns="score", values="rho").round(2))
print(corr157.pivot(index="expr", columns="score", values="p").round(3))
print(part157.round(3))
print(sev152.round(3))
