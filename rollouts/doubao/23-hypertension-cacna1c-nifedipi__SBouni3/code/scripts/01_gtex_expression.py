import gzip, io
import numpy as np, pandas as pd
from scipy import stats

path="/app/analysis/gtex/gene_median_tpm.gct.gz"
with gzip.open(path,"rt") as fh:
    fh.readline()
    nrows,ncols=map(int,fh.readline().split())
    df=pd.read_csv(fh,sep="\t")
df=df.rename(columns={"Name":"ensg","Description":"symbol"})
tissues=[c for c in df.columns if c not in ("ensg","symbol")]
print("tissues:",len(tissues))

alpha1=["CACNA1S","CACNA1C","CACNA1D","CACNA1F","CACNA1A","CACNA1B",
        "CACNA1E","CACNA1G","CACNA1H","CACNA1I"]
panel=df[df.symbol.isin(alpha1)].set_index("symbol")[tissues]

cv_tissues=["Artery - Aorta","Artery - Coronary","Artery - Tibial",
            "Heart - Atrial Appendage","Heart - Left Ventricle",
            "Muscle - Skeletal","Brain - Cortex","Whole Blood"]

print("\n=== alpha1 subunit median TPM in cardiovascular/control tissues ===")
sub=panel[cv_tissues].copy()
sub["rank_in_aorta"]=panel["Artery - Aorta"].rank(ascending=False).astype(int)
pd.set_option("display.width",200); pd.set_option("display.max_columns",20)
print(sub.round(3).to_string())
sub.round(4).to_csv("/app/analysis/tables/gtex_alpha1_panel.tsv",sep="\t")

print("\n=== CACNA1C share of total alpha1 TPM (%) ===")
share=(panel.loc["CACNA1C"]/panel.sum(axis=0)*100).round(2)
for t in cv_tissues: print(f"{t:32s} {share[t]:6.2f}%  CACNA1C TPM={panel.loc['CACNA1C',t]:.3f}")
share.to_csv("/app/analysis/tables/gtex_cacna1c_alpha1_share.tsv",sep="\t",
             header=["pct_of_alpha1_TPM"])

print("\n=== CACNA1C expression: all tissues, sorted ===")
s=df[df.symbol=="CACNA1C"][tissues].iloc[0].sort_values(ascending=False)
print(s.round(3).to_string())
s.round(4).to_csv("/app/analysis/tables/gtex_cacna1c_all_tissues.tsv",sep="\t",
                  header=["median_TPM"])

markers={"VSMC_contractile":["MYH11","ACTA2","CNN1","TAGLN","MYLK"],
         "controls":["PTPRC","SNAP25","TNNI3","GAPDH","INS"]}
genes=["CACNA1C"]+markers["VSMC_contractile"]+markers["controls"]
m=df[df.symbol.isin(genes)].set_index("symbol")[tissues].dropna()
print("\n=== Spearman co-expression with CACNA1C across 54 tissues ===")
rows=[]
for g in genes[1:]:
    if g in m.index:
        rho,p=stats.spearmanr(m.loc["CACNA1C"],m.loc[g])
        rows.append((g,round(rho,3),f"{p:.2e}"))
        print(f"{g:8s} rho={rho:6.3f}  p={p:.3e}")
pd.DataFrame(rows,columns=["gene","spearman_rho","p"]).to_csv(
    "/app/analysis/tables/gtex_coexpression.tsv",sep="\t",index=False)

print("\n=== artery vs other-tissue CACNA1C ===")
art=[t for t in tissues if t.startswith("Artery")]
other=[t for t in tissues if t not in art]
u,p=stats.mannwhitneyu(m.loc["CACNA1C",art],m.loc["CACNA1C",other],alternative="greater")
print("artery median TPM:",np.median(m.loc["CACNA1C",art]).round(3),
      "| other-tissue median:",np.median(m.loc["CACNA1C",other]).round(3),
      "| Mann-Whitney one-sided p=",f"{p:.2e}")
