"""Link 1 (expression -> phenotype): do ACLY cis-eQTL variants associate with LDL-C?
Inputs: GTEx v8 significant ACLY variant-gene pairs (06) and per-variant LDL-C summary statistics (03, lifted to GRCh38).
Tests: (a) LDL-C p-value for each tissue's lead ACLY eQTL; (b) single-instrument Wald ratio (LDL beta / eQTL slope)
with standard errors, only where the GWAS has the variant; (c) sign-concordance across all significant pairs
(how many pairs have LDL p<0.05 vs the 5% expected by chance).  This is NOT colocalisation: LD between the
eQTL SNPs and any LDL signal is not modelled."""
import pandas as pd, numpy as np, json
from scipy import stats
P = pd.read_csv("/app/analysis/tables/GTEx_v8_ACLY_signif_pairs.csv"); E = pd.read_csv("/app/analysis/tables/GTEx_v8_ACLY_egenes.csv")
P["pos38"] = P.variant_id.str.split("_").str[1].astype(int); P["ea"] = P.variant_id.str.split("_").str[2]; P["oa"] = P.variant_id.str.split("_").str[3]
k = pd.read_csv("/app/analysis/tables/gwas_kanai_chr17_window.csv"); g = pd.read_csv("/app/analysis/tables/gwas_glgc_chr17_window.csv")
k2 = k.drop_duplicates("pos38").set_index("pos38"); g2 = g.dropna(subset=["pos38"]).drop_duplicates("pos38").set_index("pos38")
def ld(krow_or_grow, ea, oa, which):
    r = krow_or_grow
    if which == "k":
        if r is None: return (np.nan,) * 4
        if r.ea == ea and r.oa == oa: return r.p, r.beta, r.se, "same"
        if r.ea == oa and r.oa == ea: return r.p, -r.beta, r.se, "flipped"
        return (np.nan,) * 4
    else:
        if r is None: return (np.nan,) * 4
        if r.a1 == ea.lower() and r.a2 == oa.lower(): return r.p, r.beta, r.se, "same"
        if r.a1 == oa.lower() and r.a2 == ea.lower(): return r.p, -r.beta, r.se, "flipped"
        return (np.nan,) * 4
rows = []
for _, r in P.iterrows():
    kr = k2.loc[r.pos38] if r.pos38 in k2.index else None; gr = g2.loc[r.pos38] if r.pos38 in g2.index else None
    kp, kb, kse, ka = ld(kr, r.ea, r.oa, "k"); gp, gb, gse, ga = ld(gr, r.ea, r.oa, "g")
    rows.append(dict(tissue=r.tissue, variant_id=r.variant_id, pos38=r.pos38, ea=r.ea, oa=r.oa, maf=r.maf, eqtl_p=r.pval_nominal, eqtl_slope=r.slope, eqtl_se=r.slope_se, ldl_p_kanai=kp, ldl_beta_kanai=kb, ldl_se_kanai=kse, ldl_alleles_kanai=ka, ldl_p_glgc=gp, ldl_beta_glgc=gb, ldl_se_glgc=gse, ldl_alleles_glgc=ga))
D = pd.DataFrame(rows); D.to_csv("/app/analysis/tables/ACLY_eqtl_vs_LDL_all_pairs.csv", index=False)
print("significant pairs:", len(D), "| present in Kanai LDL GWAS:", D.ldl_p_kanai.notna().sum(), "| in GLGC:", D.ldl_p_glgc.notna().sum())
for col in ["ldl_p_kanai", "ldl_p_glgc"]:
    v = D[col].dropna(); print(f"{col}: min p = {v.min():.3g}; pairs with LDL p<0.05: {(v<0.05).sum()} / {len(v)} = {(v<0.05).mean():.3f} (null expectation 0.05); pairs with p<1e-3: {(v<1e-3).sum()}")
# lead eQTL per tissue (min eQTL p), Wald ratio
lead = D.loc[D.groupby("tissue").eqtl_p.idxmin()].copy()
lead["wald_kanai"] = lead.ldl_beta_kanai / lead.eqtl_slope; lead["wald_se_kanai"] = lead.ldl_se_kanai / np.abs(lead.eqtl_slope)
lead["wald_p_kanai"] = 2 * stats.norm.sf(np.abs(lead.wald_kanai / lead.wald_se_kanai))
lead["wald_glgc"] = lead.ldl_beta_glgc / lead.eqtl_slope; lead["wald_se_glgc"] = lead.ldl_se_glgc / np.abs(lead.eqtl_slope)
lead["wald_p_glgc"] = 2 * stats.norm.sf(np.abs(lead.wald_glgc / lead.wald_se_glgc))
lead = lead.merge(E[["tissue", "qval"]].rename(columns={"qval": "eqtl_gene_qval"}), on="tissue")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(lead[["tissue", "variant_id", "maf", "eqtl_p", "eqtl_gene_qval", "eqtl_slope", "ldl_p_kanai", "ldl_beta_kanai", "wald_kanai", "wald_p_kanai", "ldl_p_glgc", "wald_p_glgc"]].round(4).to_string())
lead.to_csv("/app/analysis/tables/ACLY_lead_eqtl_wald.csv", index=False)
# eGene FDR summary
sigE = E[E.qval < 0.05].tissue.tolist(); print("tissues where ACLY is significant eGene at q<0.05:", len(sigE), sigE)
print("Liver:", E[E.tissue == "Liver"][["variant_id", "maf", "pval_nominal", "qval"]].to_dict("records"), "Artery_Aorta:", E[E.tissue == "Artery_Aorta"][["variant_id", "maf", "pval_nominal", "qval"]].to_dict("records"))
json.dump({"n_tissues_eGene_q05": len(sigE), "tissues_eGene_q05": sigE, "pairs_ldl_p_lt_0.05_kanai": int((D.ldl_p_kanai < 0.05).sum()), "pairs_tested_kanai": int(D.ldl_p_kanai.notna().sum()),
           "min_ldl_p_kanai": float(D.ldl_p_kanai.min()), "min_ldl_p_glgc": float(D.ldl_p_glgc.min())}, open("/app/analysis/tables/ACLY_eqtl_LDL_summary.json", "w"), indent=1)
