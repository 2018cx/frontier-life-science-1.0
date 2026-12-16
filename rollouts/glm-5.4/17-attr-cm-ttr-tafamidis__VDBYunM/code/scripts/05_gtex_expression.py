"""GTEx v8: where is TTR expressed, and does hepatic expression change with age?
Inputs: gene median TPM and per-sample TPM (GTEx v8), sample attributes,
        subject phenotypes (age bracket, sex)."""
import gzip
import json

import numpy as np
import pandas as pd
import requests
from scipy import stats

D = "/app/data/raw/gtex"
for fn in ("GTEx_Analysis_v8_Annotations_SampleAttributesDD.tsv",
           "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDD.tsv"):
    url = "https://storage.googleapis.com/adult-gtex/annotations/v8/mysql-and-tds/" + fn.replace("DD.tsv", "DD.tsv")
    r = requests.get(url, timeout=120)
    open(f"{D}/{fn}", "w").write(r.text)

med = pd.read_csv(f"{D}/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
                  sep="\t", skiprows=2, index_col=1)
med = med.drop(columns=["Name", "Description"], errors="ignore")
med = med.groupby(level=0).max() if False else med
rows = []
for t in med.columns:
    s = med[t].sort_values(ascending=False)
    rows.append((t, s["TTR"], int((s > s["TTR"]).sum()) + 1, len(s),
                 s.index[0], s.iloc[0]))
tt = pd.DataFrame(rows, columns=["tissue", "TTR_median_tpm", "TTR_rank", "n_genes",
                                 "top_gene", "top_gene_tpm"]).sort_values("TTR_median_tpm", ascending=False)
tt["TTR_percentile"] = 100 * (1 - (tt["TTR_rank"] - 0.5) / tt["n_genes"])
tt.to_csv("/app/analysis/tables/gtex_TTR_by_tissue.csv", index=False)
pd.set_option("display.width", 200)
print(tt.to_string(index=False, float_format=lambda x: f"{x:.2f}"))

heart = tt[tt.tissue.str.contains("Heart")]
liver = tt[tt.tissue == "Liver"].iloc[0]
print("\nLiver median TPM:", liver.TTR_median_tpm,
      " Heart ventricle:", heart[heart.tissue == "Heart - Left Ventricle"].TTR_median_tpm.iloc[0],
      " Heart atrial appendage:", heart[heart.tissue == "Heart - Atrial Appendage"].TTR_median_tpm.iloc[0])

# --- per-sample liver expression vs age -------------------------------------
want = None
samples = pd.read_csv(f"{D}/GTEx_Analysis_v8_Annotations_SampleAttributesDD.tsv", sep="\t")
subj = pd.read_csv(f"{D}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDD.tsv", sep="\t")
liver_ids = samples.loc[samples.SMTSD == "Liver", "SAMPID"].tolist()
with gzip.open(f"{D}/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as fh:
    fh.readline(); fh.readline()
    hdr = fh.readline().rstrip("\n").split("\t")
    idx = [hdr.index(s) for s in liver_ids]
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[0] == "ENSG00000118271.6" or p[1] == "TTR":
            vals = [float(p[i]) for i in idx]
            break
df = pd.DataFrame({"SAMPID": liver_ids, "TTR_tpm": vals})
df = df.merge(samples[["SAMPID", "SUBJID"]], on="SAMPID").merge(subj, on="SUBJID")
df["age_mid"] = df.AGE.map({"20-29": 24.5, "30-39": 34.5, "40-49": 44.5,
                            "50-59": 54.5, "60-69": 64.5, "70-79": 74.5})
print("\nLiver samples:", len(df), " with age:", df.age_mid.notna().sum())
print(df.groupby("AGE", observed=True).TTR_tpm.agg(["count", "median"]).to_string())
ok = df.dropna(subset=["age_mid"])
rho, p = stats.spearmanr(ok.age_mid, ok.TTR_tpm)
print(f"Spearman age vs liver TTR TPM: rho={rho:.3f} p={p:.3g} n={len(ok)}")
json.dump({"liver_median_tpm": float(liver.TTR_median_tpm),
           "heart_left_ventricle_median_tpm": float(heart[heart.tissue == "Heart - Left Ventricle"].TTR_median_tpm.iloc[0]),
           "liver_age_spearman_rho": float(rho), "liver_age_spearman_p": float(p), "n_liver": int(len(ok))},
          open("/app/analysis/tables/gtex_summary.json", "w"), indent=1)
df.to_csv("/app/analysis/tables/gtex_liver_TTR_by_subject.csv", index=False)
