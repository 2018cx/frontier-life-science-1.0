import gzip, numpy as np, pandas as pd, json
f="/app/analysis/data/GTEx_v8_gene_median_tpm.gct.gz"
df = pd.read_csv(f, sep="\t", skiprows=2)
print("shape", df.shape)
print("columns[:6]", list(df.columns[:6]))
print("tissues:", len(df.columns)-2)
df["gene_base"] = df["Name"].str.split(".").str[0]
targets = {"ENSG00000140675":"SLC5A2","ENSG00000100170":"SLC5A1"}
rows = {}
for ensg,gene in targets.items():
    r = df[df["gene_base"]==ensg]
    if len(r)==0: print("not found", ensg); continue
    r = r.iloc[0]
    t = r.drop(["Name","Description","gene_base"]).astype(float)
    rows[gene]=t
    print(f"\n=== {gene} ({ensg}, {r['Description']}) ===")
    print("median TPM by tissue (descending):")
    for k,v in t.sort_values(ascending=False).items():
        print(f"   {k:35s} {v:9.3f}")
    print("n tissues with median TPM>=1:", int((t>=1).sum()), "| >=0.1:", int((t>=0.1).sum()), "| max:", round(t.max(),2), "| median:", round(t.median(),3))
    x = np.log2(t.values+1)
    tau = np.sum(1 - x/x.max())/(len(x)-1)
    print("tissue-specificity tau:", round(tau,3))
    for tis in ["Heart - Left Ventricle","Heart - Atrial Appendage","Kidney - Cortex","Kidney - Medulla","Artery - Aorta","Muscle - Skeletal","Whole Blood","Liver","Brain - Cortex"]:
        if tis in t: print(f"   {tis:32s} {t[tis]:.3f}")
json.dump({g:{k:float(v) for k,v in t.items()} for g,t in rows.items()}, open("/app/analysis/out/gtex_median_tpm.json","w"), indent=1)
# rank of SLC5A2 among all genes within kidney cortex
kc = df.set_index("gene_base")["Kidney - Cortex"].astype(float)
print("\nSLC5A2 rank in Kidney - Cortex among all genes:", int((kc > kc.loc["ENSG00000140675"]).sum())+1, "of", len(kc))
lv = df.set_index("gene_base")["Heart - Left Ventricle"].astype(float)
print("SLC5A2 rank in Heart - Left Ventricle:", int((lv > lv.loc["ENSG00000140675"]).sum())+1, "of", len(lv))
print("SLC5A2 median TPM in heart LV:", lv.loc["ENSG00000140675"], "| genes with TPM>0 in heart LV:", int((lv>0).sum()))
