import pandas as pd, numpy as np, re
from scipy import stats

raw = pd.read_csv("gse1724/E-GEOD-1724-processed-data-1463791823.txt",
                  sep="\t", header=0, index_col=0)
raw = raw[~raw.index.astype(str).str.startswith("Composite")]
raw = raw.apply(pd.to_numeric, errors="coerce")
logm = np.log2(raw)
print("matrix:", logm.shape)

m = pd.read_csv("gse1724/u95_mapping.tsv", sep="\t")
gene2probes = m.dropna(subset=["AFFY HG U95Av2 probe"]).groupby("HGNC symbol")["AFFY HG U95Av2 probe"].apply(lambda s: sorted(set(s))).to_dict()
panel = ["TNIK","ACTA2","COL1A1","COL1A2","COL3A1","FN1","TAGLN","SERPINE1","CTGF","MMP7","VIM","SPP1","TGFB1","CDH2","PDGFB","PECAM1","EPCAM","PTPRC"]
# choose highest-mean probeset per gene
chosen = {}
for g in panel:
    ps = [p for p in gene2probes.get(g, []) if p in logm.index]
    if ps:
        chosen[g] = logm.loc[ps].mean(axis=1).idxmax()
gmat = logm.loc[list(chosen.values())].rename(index={v: k for k, v in chosen.items()})

cols = pd.Series(logm.columns)
donor = cols.str.extract(r"^(IPF\d|Control \d|FASSc\d)")[0]
treat = np.where(cols.str.contains("TGFbeta"), "TGF", "medium")
design = pd.DataFrame({"sample": cols, "donor": donor, "treat": treat})
print(design.groupby(["donor","treat"]).size().unstack())

rows = []
for g in gmat.index:
    wide = pd.DataFrame({"donor": donor.values, "treat": treat, "v": gmat.loc[g].values})
    piv = wide.pivot(index="donor", columns="treat", values="v").dropna()
    d = piv["TGF"] - piv["medium"]
    t, pt = stats.ttest_rel(piv["TGF"], piv["medium"])
    try:
        w, pw = stats.wilcoxon(piv["TGF"], piv["medium"])
    except ValueError:
        pw = np.nan
    rows.append((g, chosen[g], len(piv), round(2 ** d.mean(), 3), round(d.mean(), 3),
                 round(pt, 5), round(pw, 4), ";".join(f"{x:+.2f}" for x in d.values)))
res = pd.DataFrame(rows, columns=["gene","probeset","n_pairs","FC_TGF_medium","log2FC","paired_t_p","wilcoxon_p","per_pair_log2FC"])
res["BH_FDR"] = stats.false_discovery_control(res.paired_t_p.fillna(1), method="bh")
res = res.sort_values("paired_t_p")
print(res.to_string(index=False))
res.to_csv("gse1724_gene_results.csv", index=False)

# IPF vs control fibroblasts at baseline (medium only)
base = design[design.treat == "medium"]
base_g = gmat[base["sample"].values]
ipf = base[base.donor.str.startswith("IPF")]["sample"].values
ctl = base[base.donor.str.startswith("Control")]["sample"].values
rows2 = []
for g in gmat.index:
    a, b = gmat.loc[g, ipf], gmat.loc[g, ctl]
    t, p = stats.ttest_ind(a, b, equal_var=False)
    rows2.append((g, round(2 ** (a.mean()-b.mean()), 3), round(a.mean()-b.mean(), 3), round(p, 4)))
r2 = pd.DataFrame(rows2, columns=["gene","FC_IPF_control_medium","log2FC","welch_p"]).sort_values("welch_p")
print("\nBaseline (medium only) IPF fibroblast lines vs normal lines (n=3 vs 3):")
print(r2.to_string(index=False))
r2.to_csv("gse1724_baseline_results.csv", index=False)
