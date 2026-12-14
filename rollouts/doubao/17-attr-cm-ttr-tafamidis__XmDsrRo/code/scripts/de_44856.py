import pandas as pd, numpy as np, json
from scipy import stats
from statsmodels.stats.multitest import multipletests

base = "/app/analysis/data/geod44856"
samples = {"GSM1092649": "WT", "GSM1092650": "WT", "GSM1092651": "WT",
           "GSM1092652": "V30M", "GSM1092653": "V30M", "GSM1092654": "V30M"}
mats = []
for gsm in samples:
    df = pd.read_csv(f"{base}/{gsm}.txt", sep="\t").set_index("ID_REF")
    df.columns = [gsm]
    mats.append(df)
mat = pd.concat(mats, axis=1)
print("matrix:", mat.shape)
qc = mat.describe().loc[["mean", "50%", "std"]].round(3)
qc.to_csv("/app/analysis/results/geod44856_sample_qc.tsv", sep="\t")

wt = [g for g, k in samples.items() if k == "WT"]
vm = [g for g, k in samples.items() if k == "V30M"]
res = []
for probe, row in mat.iterrows():
    a, b = row[vm].values.astype(float), row[wt].values.astype(float)
    t, p = stats.ttest_ind(a, b, equal_var=False)
    res.append((probe, np.mean(a) - np.mean(b), t, p))
de = pd.DataFrame(res, columns=["probe", "log2FC_V30M_minus_WT", "t", "p"]).set_index("probe")
de["fdr_bh"] = multipletests(de["p"], method="fdr_bh")[1]

pmap = pd.read_csv("/app/analysis/data/biomart_probe_map.tsv", sep="\t")
pmap.columns = ["probe", "gene", "ensg"]
pmap = pmap.dropna(subset=["probe"]).drop_duplicates("probe").set_index("probe")
de = de.join(pmap, how="left")
de = de.sort_values("p")
de.to_csv("/app/analysis/results/geod44856_de.tsv", sep="\t")

sig = de[de.fdr_bh < 0.05]
print("probes tested:", len(de), "| FDR<0.05:", len(sig), "| nominal p<0.01:", (de.p < 0.01).sum())
print("\nTop 15 by p:")
print(de.head(15)[["log2FC_V30M_minus_WT", "p", "fdr_bh", "gene"]].to_string())
print("\nTTR probes:")
print(de[de.gene == "TTR"][["log2FC_V30M_minus_WT", "p", "fdr_bh"]].to_string())
focus = ["HSPA5", "DDIT3", "ATF4", "HSPA1A", "HSPB1", "HSP90B1", "PDIA4", "XBP1",
         "ICAM1", "VCAM1", "SELP", "IL6", "TNF", "B2M", "TTR", "RBP4", "APOE", "CLU"]
sub = de[de.gene.isin(focus)].sort_values("p")
print("\nFocus genes (one best probe each):")
print(sub.groupby("gene").head(1)[["log2FC_V30M_minus_WT", "p", "fdr_bh"]].to_string())
json.dump({"n_probes": int(len(de)), "n_fdr05": int(len(sig)),
           "n_p001": int((de.p < 0.001).sum())}, open("/app/analysis/results/geod44856_summary.json", "w"))
