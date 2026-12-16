import gzip, numpy as np, pandas as pd
f = "GTEx_v8_gene_median_tpm.gct.gz"
df = pd.read_csv(f, sep="\t", skiprows=2)
print("shape", df.shape, "cols[:6]", list(df.columns[:6]))
tissues = [c for c in df.columns if c not in ("Name","Description")]
print("n tissues", len(tissues))
X = df[tissues].to_numpy(dtype=float)
genes = df["Description"].to_numpy()
idx = {g:i for i,g in enumerate(genes)}
out = {}
for g in ["ATP4A","ATP4B"]:
    i = idx[g]
    v = X[i]
    order = np.argsort(-v)
    tot = v.sum()
    print(f"\n== {g} (ENSG {df['Name'][i]})")
    print("  top tissues:", [(tissues[j], round(v[j],2)) for j in order[:6]])
    print("  stomach TPM = %.1f ; fraction of all-tissue TPM = %.4f" % (v[tissues.index("Stomach")], v[tissues.index("Stomach")]/tot))
    print("  tissues with TPM>1: %d ; >10: %d ; >50: %d" % ((v>1).sum(), (v>10).sum(), (v>50).sum()))
    print("  rank within stomach across all genes: %d / %d" % (int((X[:, tissues.index('Stomach')] > v[tissues.index('Stomach')]).sum())+1, len(genes)))
    # tau specificity
    vmax = v.max()
    tau = np.sum(1 - v/vmax)/(len(v)-1)
    print("  tau specificity = %.3f" % tau)
    out[g] = dict(stomach=float(v[tissues.index("Stomach")]), frac=float(v[tissues.index("Stomach")]/tot), tau=float(tau),
                  top=[(tissues[j], float(v[j])) for j in order[:6]])
# pathway panel
panel = ["ATP4A","ATP4B","HRH2","CCKBR","CHRM3","GAST","KCNQ1","KCNE2","SLC4A2","CA2","AQP4","GPR68","MUC1","ATP1A1","ATP1A2","ATP1B1","ATP1B3","ATP1B4"]
si = tissues.index("Stomach")
print("\n== panel: stomach median TPM vs max other tissue")
for g in panel:
    if g not in idx: print(f"  {g}: not found"); continue
    v = X[idx[g]]; mx_other = np.delete(v, si).max()
    j = int(np.argmax(np.where(np.arange(len(v))==si, -1, v)))
    print(f"  {g:8s} stomach={v[si]:9.2f}  max_other={mx_other:9.2f} ({tissues[j]})  ratio={v[si]/max(mx_other,1e-9):8.2f}")
import json; json.dump(out, open("gtex_atp4.json","w"), indent=1)
