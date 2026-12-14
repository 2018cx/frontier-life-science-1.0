#!/usr/bin/env python3
"""
SEA-AD pseudobulk analysis: type-I interferon / TYK2 pathway vs TDP-43 (LATE)
pathology in human post-mortem AD brain.

Inputs (public AWS Open Data, SEA-AD, downloaded 2026-12):
  Multiregion_2026/pseudobulk_objects/SEAAD_{Immune,Astrocyte,DG}_*_pseudobulked.h5ad
Evidence level target: donor-level association with covariate controls
(NOT causal). All pathology labels come from SEA-AD donor metadata.
"""
import json, warnings
import numpy as np, pandas as pd
import anndata as ad
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")

DATA="/app/analysis/data/seaad"
OUT="/app/analysis/results"

# Hand-curated canonical type-I interferon-stimulated genes (ISGs), chosen a
# priori from classical IFN biology (JAK-STAT -> ISGF3 targets). No pathway
# database was queried. TYK2/JAK-STAT receptor machinery tracked separately.
ISG_PANEL = ["IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3",
             "OASL","IFI6","IFI27","IFI44","IFI44L","STAT1","IRF7","IRF9",
             "IFITM1","IFITM3","BST2","RSAD2","USP18","HERC5","XAF1","TRIM22",
             "GBP1","GBP2","ISG20","PLSCR1","EIF2AK2","CXCL10"]
JAKSTAT = ["TYK2","JAK1","JAK2","JAK3","IFNAR1","IFNAR2","STAT1","STAT2",
           "IRF9","IFNGR1","IFNGR2"]

OADC_ORD = {"Not AD":0,"Low":1,"Intermediate":2,"High":3}
LATE_ORD = {"Not Identified":0,"LATE Stage 1":1,"LATE Stage 2":2,"LATE Stage 3":3}

def load_class(fname, label):
    a = ad.read_h5ad(f"{DATA}/{fname}")
    # aggregate supertype pseudobulks -> donor x region counts
    meta = a.obs.copy()
    X = np.asarray(a.X)
    keys = ["Donor ID","Brain Region"]
    groups = meta.groupby(keys, observed=True).indices
    rows, idx = [], []
    for (donor, region), ii in groups.items():
        m = meta.iloc[ii]
        rows.append({
            "donor": donor, "region": region, "cell_class": label,
            "n_nuclei": int(m["Number of nuclei"].sum()),
            "n_supertypes": len(ii),
            "LATE": m["LATE"].iloc[0],
            "OADC": m["Overall AD neuropathological Change"].iloc[0],
            "Braak": m["Braak"].iloc[0], "Thal": m["Thal"].iloc[0],
            "CERAD": m["CERAD score"].iloc[0],
            "age": float(m["Age at Death"].iloc[0]),
            "sex": str(m["Sex"].iloc[0]),
            "PMI": float(m["PMI"].iloc[0]) if pd.notna(m["PMI"].iloc[0]) else np.nan,
            "RIN": float(m["RIN"].iloc[0]) if pd.notna(m["RIN"].iloc[0]) else np.nan,
            "APOE": str(m["APOE Genotype"].iloc[0]),
            "cog": str(m["Cognitive Status"].iloc[0]),
        })
        idx.append((donor, region))
    M = pd.DataFrame(rows).set_index(pd.MultiIndex.from_tuples(idx, names=["donor","region"]))
    # summed raw UMI counts
    genes = list(a.var.index)
    C = np.zeros((len(groups), len(genes)))
    for k, ii in enumerate(groups.values()):
        C[k] = np.asarray(X[ii].sum(axis=0)).ravel()
    counts = pd.DataFrame(C, index=M.index, columns=genes)
    return M, counts

def analyze(label, fname, min_nuclei=50):
    M, counts = load_class(fname, label)
    lib = counts.sum(axis=1)
    cpm = counts.div(lib, axis=0) * 1e6
    logcpm = np.log2(cpm + 0.5)
    keep_genes = ISG_PANEL + [g for g in JAKSTAT if g not in ISG_PANEL]
    keep_genes = [g for g in keep_genes if g in logcpm.columns]
    M = M.copy()
    M["lib"] = lib
    M["late_ord"] = M["LATE"].map(LATE_ORD)
    M["oadc_ord"] = M["OADC"].map(OADC_ORD)
    M["LATE_pos"] = (M["late_ord"] >= 1).astype(int)
    M["is_AD"] = M["OADC"].isin(["Intermediate","High"]).astype(int)
    M["apoe4"] = M["APOE"].apply(lambda s: 1 if "4" in s else 0)
    # ISG score: mean of within-region z-scored logCPM across detected ISGs
    present = [g for g in ISG_PANEL if g in logcpm.columns]
    det = (counts[present] > 0).mean(axis=0)
    present = [g for g in present if det[g] >= 0.25]
    z = logcpm[present].groupby(level="region").transform(
        lambda d: (d - d.mean()) / d.std(ddof=0))
    M["ISG_score"] = z.mean(axis=1)
    for g in keep_genes:
        M[g + "_logCPM"] = logcpm[g]
    # sample filter
    F = M[(M["LATE"] != "Unclassifiable") & (M["n_nuclei"] >= min_nuclei)].copy()
    return M, F, logcpm, counts, present

def mw(x, y):
    u, p = stats.mannwhitneyu(x, y, alternative="two-sided")
    nx, ny = len(x), len(y)
    rb = 2*u/(nx*ny) - 1
    return p, rb

def welch(x, y):
    t, p = stats.ttest_ind(x, y, equal_var=False)
    nx, ny = len(x), len(y)
    d = (np.mean(x)-np.mean(y)) / np.sqrt(((nx-1)*np.var(x,ddof=1)+(ny-1)*np.var(y,ddof=1))/(nx+ny-2))
    return p, d

def ols_adjusted(F, outcome, pooled=False):
    d = F.copy()
    d["sexM"] = (d["sex"] == "Male").astype(int)
    d["lognuc"] = np.log10(d["n_nuclei"])
    feats = ["LATE_pos","oadc_ord","age","sexM","PMI","RIN","lognuc"]
    d = d.dropna(subset=feats+[outcome])
    if pooled:
        d = pd.concat([d, pd.get_dummies(d["region"], prefix="reg", drop_first=True).astype(float)], axis=1)
        feats += [c for c in d.columns if c.startswith("reg_")]
    X = sm.add_constant(d[feats].astype(float))
    res = sm.OLS(d[outcome].astype(float), X).fit(cov_type="cluster",
            cov_kwds={"groups": d["donor"]}) if pooled else sm.OLS(
            d[outcome].astype(float), X).fit()
    return res

summary = []
gene_tables = {}
for label, fname in [("Immune","SEAAD_Immune_pseudobulk.h5ad"),
                     ("Astrocyte","SEAAD_Astrocyte_pseudobulk.h5ad"),
                     ("DG_neuron","SEAAD_DG_pseudobulk.h5ad")]:
    M, F, logcpm, counts, isgs = analyze(label, fname)
    print(f"\n================ {label} ================")
    print("all donor-region rows:", len(M), "| after nuclei>=50 & classifiable:", len(F),
          "| donors:", F.index.get_level_values("donor").nunique())
    for region in (["HIP","MTG"] if label != "DG_neuron" else ["HIP"]):
        Fr = F[F["region"] == region] if region in F["region"].values else F
        if not len(Fr): continue
        ad_pos = Fr[(Fr["is_AD"] == 1) & (Fr["LATE_pos"] == 1)]
        ad_neg = Fr[(Fr["is_AD"] == 1) & (Fr["LATE_pos"] == 0)]
        ctl_neg = Fr[(Fr["is_AD"] == 0) & (Fr["LATE_pos"] == 0)]
        nonad_pos = Fr[(Fr["is_AD"] == 0) & (Fr["LATE_pos"] == 1)]
        print(f"\n--- {label} {region}: n(AD LATE+)={len(ad_pos)} n(AD LATE-)={len(ad_neg)} "
              f"n(nonAD LATE-)={len(ctl_neg)} n(nonAD LATE+)={len(nonad_pos)}")
        for outcome in ["ISG_score","TYK2_logCPM"]:
            if len(ad_pos) >= 4 and len(ad_neg) >= 4:
                p1, rb = mw(ad_pos[outcome], ad_neg[outcome])
                pw, d = welch(ad_pos[outcome], ad_neg[outcome])
                print(f"  {outcome:14s} AD LATE+ vs AD LATE-: mean {ad_pos[outcome].mean():.3f} vs "
                      f"{ad_neg[outcome].mean():.3f} | MW p={p1:.4g} rb={rb:+.2f} | Welch p={pw:.4g} d={d:+.2f}")
                summary.append(dict(cell_class=label, region=region, outcome=outcome,
                    contrast="AD_LATEpos_vs_AD_LATEneg", n1=len(ad_pos), n0=len(ad_neg),
                    mean1=ad_pos[outcome].mean(), mean0=ad_neg[outcome].mean(),
                    mw_p=p1, rank_biserial=rb, welch_p=pw, cohens_d=d))
            if len(ad_pos) >= 4 and len(ctl_neg) >= 4:
                p1, rb = mw(ad_pos[outcome], ctl_neg[outcome])
                pw, d = welch(ad_pos[outcome], ctl_neg[outcome])
                print(f"  {outcome:14s} AD LATE+ vs nonAD LATE-: MW p={p1:.4g} rb={rb:+.2f} | Welch p={pw:.4g} d={d:+.2f}")
                summary.append(dict(cell_class=label, region=region, outcome=outcome,
                    contrast="AD_LATEpos_vs_nonAD_LATEneg", n1=len(ad_pos), n0=len(ctl_neg),
                    mean1=ad_pos[outcome].mean(), mean0=ctl_neg[outcome].mean(),
                    mw_p=p1, rank_biserial=rb, welch_p=pw, cohens_d=d))
        # covariate-adjusted models
        try:
            r_isl = ols_adjusted(Fr, "ISG_score")
            r_tyk = ols_adjusted(Fr, "TYK2_logCPM")
            print(f"  OLS(adj) ISG  LATE+ coef={r_isl.params['LATE_pos']:+.3f} p={r_isl.pvalues['LATE_pos']:.4g} "
                  f"| OADC coef={r_isl.params['oadc_ord']:+.3f} p={r_isl.pvalues['oadc_ord']:.4g} n={int(r_isl.nobs)}")
            print(f"  OLS(adj) TYK2 LATE+ coef={r_tyk.params['LATE_pos']:+.3f} p={r_tyk.pvalues['LATE_pos']:.4g} "
                  f"| OADC coef={r_tyk.params['oadc_ord']:+.3f} p={r_tyk.pvalues['oadc_ord']:.4g} n={int(r_tyk.nobs)}")
            summary.append(dict(cell_class=label, region=region, outcome="ISG_score",
                contrast="OLS_LATEpos_adjusted", n1=int(r_isl.nobs), n0="",
                mean1=r_isl.params["LATE_pos"], mean0=r_isl.pvalues["LATE_pos"],
                mw_p=r_isl.pvalues["LATE_pos"], rank_biserial=r_isl.params["oadc_ord"],
                welch_p=np.nan, cohens_d=np.nan))
            summary.append(dict(cell_class=label, region=region, outcome="TYK2_logCPM",
                contrast="OLS_LATEpos_adjusted", n1=int(r_tyk.nobs), n0="",
                mean1=r_tyk.params["LATE_pos"], mean0=r_tyk.pvalues["LATE_pos"],
                mw_p=r_tyk.pvalues["LATE_pos"], rank_biserial=r_tyk.params["oadc_ord"],
                welch_p=np.nan, cohens_d=np.nan))
        except Exception as e:
            print("  OLS failed:", e)
        # gene-level adjusted DE (focused set), BH within set
        gr = []
        for g in isgs + [g for g in JAKSTAT if g in Fr.columns]:
            col = g + "_logCPM"
            if col not in Fr.columns: continue
            try:
                rr = ols_adjusted(Fr, col)
                gr.append(dict(gene=g, coef=rr.params["LATE_pos"], p=rr.pvalues["LATE_pos"],
                               oadc_coef=rr.params["oadc_ord"], oadc_p=rr.pvalues["oadc_ord"]))
            except Exception:
                pass
        gdf = pd.DataFrame(gr)
        if len(gdf):
            gdf["fdr_bh"] = multipletests(gdf["p"], method="fdr_bh")[1]
            gdf = gdf.sort_values("p")
            gene_tables[f"{label}_{region}"] = gdf
            print("  top LATE-associated genes (adj OLS):")
            print(gdf.head(10).to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    # pooled across regions with region FE + donor-clustered SE
    if label != "DG_neuron":
        try:
            rp = ols_adjusted(F, "ISG_score", pooled=True)
            rt = ols_adjusted(F, "TYK2_logCPM", pooled=True)
            print(f"\n  POOLED {label} (region FE, donor-clustered): ISG LATE+ coef={rp.params['LATE_pos']:+.3f} "
                  f"p={rp.pvalues['LATE_pos']:.4g} n={int(rp.nobs)} | TYK2 coef={rt.params['LATE_pos']:+.3f} "
                  f"p={rt.pvalues['LATE_pos']:.4g}")
        except Exception as e:
            print("  pooled OLS failed:", e)

pd.DataFrame(summary).to_csv(f"{OUT}/group_tests.csv", index=False)
with pd.ExcelWriter(f"{OUT}/gene_level_LATE_associations.xlsx") as xl:
    for k, gdf in gene_tables.items():
        gdf.to_excel(xl, sheet_name=k[:31], index=False)
print("\nsaved results to", OUT)
