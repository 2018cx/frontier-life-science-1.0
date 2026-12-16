"""Link 1/2 tissue expression: GTEx v8 median TPM (release file, 54 tissues, 56,200 genes).
Computes per-tissue median TPM for ACLY and controls, tissue-specificity, and liver-vs-artery
co-expression (needs per-sample file if available; here medians only)."""
import pandas as pd, numpy as np, json
f = "/app/data/raw/gtex_v8_gene_median_tpm.gct.gz"
df = pd.read_csv(f, sep="\t", skiprows=2, dtype=str)
df = df.rename(columns={"Name": "gene_id", "Description": "symbol"})
expr = df.drop(columns=["gene_id", "symbol"]).astype(float); expr.index = df["symbol"].str.upper()
expr.insert(0, "gene_id", df["gene_id"].values)
genes = ["ACLY", "SLC27A1", "SLC27A2", "SLC27A3", "SLC27A4", "SLC27A5", "SLC27A6", "HMGCR", "LDLR", "SREBF2", "PCSK9", "ACACA", "FASN", "IDI1", "DHCR7", "ABCA1", "ABCG1", "NPC1", "HMGCS1", "CYP7A1", "ALB", "MYH2", "CD68", "ACTA2", "PECAM1"]
genes = [g for g in genes if g in expr.index]
sub = expr.loc[genes]
sub.to_csv("/app/analysis/tables/gtex_median_tpm_selected.csv")
# tissue specificity: fraction of total expression across tissues in liver, and liver/muscle ratio
tissues = [c for c in expr.columns if c != "gene_id"]
frac = sub[tissues].div(sub[tissues].sum(axis=1), axis=0)
summary = pd.DataFrame({
    "median_tpm_across_tissues": sub[tissues].median(axis=1),
    "max_tissue": sub[tissues].idxmax(axis=1), "max_tpm": sub[tissues].max(axis=1),
    "liver_tpm": sub["Liver"], "artery_aorta_tpm": sub["Artery - Aorta"], "artery_coronary_tpm": sub["Artery - Coronary"], "artery_tibial_tpm": sub["Artery - Tibial"],
    "muscle_skeletal_tpm": sub["Muscle - Skeletal"], "whole_blood_tpm": sub["Whole Blood"],
    "frac_of_total_in_liver": frac["Liver"], "frac_in_arteries": frac[["Artery - Aorta", "Artery - Coronary", "Artery - Tibial"]].sum(axis=1),
    "liver_over_muscle": sub["Liver"] / sub["Muscle - Skeletal"], "liver_over_aorta": sub["Liver"] / sub["Artery - Aorta"]})
summary.to_csv("/app/analysis/tables/gtex_expression_summary.csv")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(summary.round(2).to_string())
# liver-enrichment rank of SLC27A3 among all genes
frac_all = expr[tissues].div(expr[tissues].sum(axis=1) + 1e-9, axis=0)
for g in ["ACLY", "SLC27A3", "HMGCR", "LDLR"]:
    r = (frac_all["Liver"] > frac_all.loc[g, "Liver"]).mean()
    print(f"{g}: liver fraction rank percentile among {len(frac_all)} genes = {1-r:.3f}; tissues with TPM>=20: {(expr.loc[g, tissues] >= 20).sum()} / {len(tissues)}")
print("tissues:", len(tissues))
