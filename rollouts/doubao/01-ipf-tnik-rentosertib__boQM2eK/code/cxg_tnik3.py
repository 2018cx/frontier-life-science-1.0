import warnings; warnings.filterwarnings("ignore")
import cellxgene_census, numpy as np, pandas as pd
from scipy import stats

DS = "9f222629-9e39-47d0-b83f-e08d610c7479"
GENES = ["TNIK","MMP7","COL1A1","ACTA2","TAGLN"]
with cellxgene_census.open_soma(census_version="2025-11-08") as census:
    hs = census["census_data"]["homo_sapiens"]
    o = hs.obs.read(
        value_filter='dataset_id == "%s" and tissue == "lung" and disease in ["pulmonary fibrosis","normal"]' % DS,
        column_names=["soma_joinid","cell_type","disease","donor_id","assay","sex","development_stage"]
    ).concat().to_pandas()
    fib = o[o.cell_type.str.contains("fibro|myofib", case=False, na=False)].reset_index(drop=True)
    print("fibro-lineage cells:", len(fib), fib.disease.value_counts().to_dict(), flush=True)
    ids = fib.soma_joinid.values.astype(np.int64)
    var_filter = 'feature_name in %s' % str(GENES).replace("'", '"')
    ad = cellxgene_census.get_anndata(
        census, organism="homo_sapiens", X_name="normalized",
        obs_coords=ids, var_value_filter=var_filter,
        obs_column_names=["soma_joinid","cell_type","disease","donor_id","assay","sex","development_stage"],
        var_column_names=["feature_id","feature_name"])
print("anndata:", ad.shape, flush=True)
ad = ad.to_memory()
X = pd.DataFrame(ad.X.toarray(), columns=ad.var.feature_name.values, index=ad.obs.index)
fib2 = ad.obs.copy()
for g in GENES:
    fib2[g] = X[g].values
fib2.to_csv("cxg_tnik_cells.csv.gz", index=False)

rows = []
for (ct, dis), grp in fib2.groupby(["cell_type","disease"], observed=True):
    rows.append((ct, dis, len(grp), grp.donor_id.nunique(),
                 *(grp[g].mean() for g in GENES),
                 *((grp[g] > 0).mean() for g in GENES)))
summ = pd.DataFrame(rows, columns=["cell_type","disease","n_cells","n_donors"]+
                    [g+"_mean" for g in GENES]+[g+"_pct" for g in GENES])
summ.to_csv("cxg_tnik_celltype_summary.csv", index=False)
print("\n=== cell-type x disease ===")
print(summ[["cell_type","disease","n_cells","n_donors","TNIK_mean","TNIK_pct","MMP7_mean","COL1A1_mean","ACTA2_mean"]].round(3).to_string(index=False))

pb = fib2.groupby(["cell_type","disease","donor_id"], observed=True)[GENES].mean().reset_index()
pb.to_csv("cxg_tnik_donor_pseudobulk.csv", index=False)
out = []
for ct, grp in pb.groupby("cell_type", observed=True):
    pf = grp[grp.disease == "pulmonary fibrosis"]; nm = grp[grp.disease == "normal"]
    if len(pf) < 5 or len(nm) < 5:
        continue
    for g in GENES:
        u, p = stats.mannwhitneyu(pf[g], nm[g], alternative="two-sided")
        out.append((ct, g, len(pf), len(nm), pf[g].mean(), nm[g].mean(),
                    2**(pf[g].mean()-nm[g].mean()), p))
res = pd.DataFrame(out, columns=["cell_type","gene","n_PF_donors","n_normal_donors",
                                 "PF_mean","normal_mean","ratio_2delta","MWU_p"])
res["BH_FDR_within_table"] = stats.false_discovery_control(res.MWU_p.values, method="bh")
res = res.sort_values(["cell_type","MWU_p"])
res.to_csv("cxg_tnik_donor_tests.csv", index=False)
print("\n=== donor-level Mann-Whitney PF vs normal (per cell type) ===")
print(res.round(4).to_string(index=False))

pool = fib2.groupby(["disease","donor_id"], observed=True)[GENES].mean().reset_index()
print("\n=== pooled fibro-lineage, donor-level ===")
for g in GENES:
    pf = pool[pool.disease=="pulmonary fibrosis"][g]; nm = pool[pool.disease=="normal"][g]
    u,p = stats.mannwhitneyu(pf, nm, alternative="two-sided")
    print(f"{g}: PF {len(pf)} donors mean {pf.mean():.4f} | normal {len(nm)} mean {nm.mean():.4f} | 2^delta {2**(pf.mean()-nm.mean()):.3f} | MWU p={p:.3e}")
