"""BRAF/MAPK dependency in genome-wide CRISPR screens (DepMap 24Q2, Chronos gene effect),
stratified by BRAF codon-600 genotype called from genomic coordinates in the
DepMap somatic MAF (GRCh38 chr7:140753336 A>T = V600E; 140753337 C>T = V600K).
"""
import numpy as np, pandas as pd, json
from scipy.stats import mannwhitneyu, fisher_exact

D = "/app/data/raw/depmap"
ge = pd.read_csv(f"{D}/CRISPRGeneEffect.csv", index_col=0)
ge.columns = [c.split(" (")[0] for c in ge.columns]
print("gene effect matrix", ge.shape)

m = pd.read_csv(f"{D}/Model.csv", low_memory=False).set_index("ModelID")

maf = pd.read_csv(f"{D}/OmicsSomaticMutationsMAFProfile.maf", sep="\t",
                  usecols=["Chromosome", "Start_Position", "End_Position",
                           "Reference_Allele", "Tumor_Seq_Allele2",
                           "Tumor_Sample_Barcode", "Protein_Change", "Hugo_Symbol"],
                  low_memory=False)
prof = pd.read_csv(f"{D}/OmicsProfiles.csv")
maf["ModelID"] = maf.Tumor_Sample_Barcode.map(prof.drop_duplicates("ProfileID").set_index("ProfileID").ModelID)
v600e = maf[(maf.Chromosome.isin(["7","chr7"])) & (maf.Start_Position == 140753336)
            & (maf.End_Position == 140753336) & (maf.Reference_Allele == "A")
            & (maf.Tumor_Seq_Allele2 == "T")].ModelID.unique()
v600k = maf[(maf.Chromosome.isin(["7","chr7"])) & (maf.Start_Position == 140753337)
            & (maf.End_Position == 140753337) & (maf.Reference_Allele == "C")
            & (maf.Tumor_Seq_Allele2 == "T")].ModelID.unique()
braf_other = maf[(maf.Hugo_Symbol == "BRAF") & (maf.Protein_Change.notna())
                 & (maf.Protein_Change.str.startswith("p."))].ModelID.unique()
braf_other = set(braf_other) - set(v600e) - set(v600k)
nras_q61 = maf[(maf.Hugo_Symbol == "NRAS") & (maf.Protein_Change.str.startswith("p.Q61", na=False))].ModelID.unique()
assert maf.ModelID.isna().sum()==0, "unmapped profile ids"
print("V600E models", len(v600e), "V600K", len(v600k), "other BRAF", len(braf_other), "NRAS Q61", len(nras_q61))

meta = m.reindex(ge.index)
meta["BRAF_class"] = "BRAF_WT"
meta.loc[meta.index.isin(braf_other), "BRAF_class"] = "BRAF_other"
meta.loc[meta.index.isin(v600k), "BRAF_class"] = "V600K"
meta.loc[meta.index.isin(v600e), "BRAF_class"] = "V600E"
meta["NRAS_Q61"] = meta.index.isin(nras_q61)
meta.to_csv("/app/analysis/tables/depmap_model_braf_class.csv")
skin = meta.OncotreeLineage == "Skin"
print(pd.crosstab(meta.OncotreePrimaryDisease, meta.BRAF_class))


def cliff(a, b):
    # probability that a random V600E line is more dependent than a random control line
    a, b = np.asarray(a), np.asarray(b)
    gt = (a[:, None] > b[None, :]).mean()
    eq = (a[:, None] == b[None, :]).mean()
    return 2 * gt + eq - 1  # Cliff's delta = P(a>b) - P(a<b)


genes = ["BRAF", "RAF1", "ARAF", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3",
         "KRAS", "NRAS", "HRAS", "EGFR", "PIK3CA", "AKT1", "MTOR", "CDK4", "TP53", "BRCA1", "ATM"]
genes = [g for g in genes if g in ge.columns]
rows = []
for scope_name, scope in [("Skin", skin), ("All lineages", pd.Series(True, index=ge.index))]:
    case = scope & (meta.BRAF_class == "V600E").values
    for ctrl_name, ctrl in [("BRAF_WT", scope & (meta.BRAF_class == "BRAF_WT").values),
                            ("BRAF_WT_NRAS_Q61", scope & (meta.BRAF_class == "BRAF_WT").values & meta.NRAS_Q61.values)]:
        for g in genes:
            a, b = ge.loc[case, g].dropna(), ge.loc[ctrl, g].dropna()
            if len(a) < 3 or len(b) < 3:
                continue
            rows.append(dict(scope=scope_name, comparison=f"V600E_vs_{ctrl_name}", gene=g,
                             n_case=len(a), n_ctrl=len(b),
                             median_case=a.median(), median_ctrl=b.median(),
                             frac_dep_case=(a < -0.5).mean(), frac_dep_ctrl=(b < -0.5).mean(),
                             cliff_delta=cliff(a, b),
                             p_mwu=mannwhitneyu(a, b, alternative="two-sided").pvalue,
                             OR_dep=fisher_exact([[(a < -0.5).sum(), (a >= -0.5).sum()],
                                                  [(b < -0.5).sum(), (b >= -0.5).sum()]])[0]))
res = pd.DataFrame(rows)
res.to_csv("/app/analysis/tables/depmap_dependency_by_genotype.csv", index=False)
pd.set_option("display.width", 250)
print(res.round(3).to_string())

# Genome-wide ranking: which genes are most selectively dependent in V600E vs BRAF-WT lines?
from scipy.stats import rankdata
def cliff_mat(X, case, ctrl):
    """Cliff's delta for every column, NaN columns tolerated (column-wise ranks)."""
    A, B = X[case], X[ctrl]
    n1 = (~np.isnan(A)).sum(axis=0); n2 = (~np.isnan(B)).sum(axis=0)
    sub = np.vstack([A, B])
    sub = np.where(np.isnan(sub), np.inf, sub)  # NaN ranks last; valid ranks unaffected
    r = np.apply_along_axis(rankdata, 0, sub)  # average ranks for ties
    R1 = np.where(np.isnan(A), 0, r[:len(A)]).sum(axis=0)
    U = R1 - n1 * (n1 + 1) / 2  # Mann-Whitney U from the ranks
    out = np.full(X.shape[1], np.nan)
    ok = (n1 >= 3) & (n2 >= 3)
    out[ok] = 2 * U[ok] / (n1[ok] * n2[ok]) - 1  # Cliff's delta = 2*U/(n1*n2) - 1
    return out
def cliff_scalar(a, b):
    return cliff(a, b)
rng = np.random.default_rng(0)
X = ge.values
for scope_name, scope in [("Skin", skin), ("All lineages", pd.Series(True, index=ge.index))]:
    case = scope & (meta.BRAF_class == "V600E").values
    ctrl = scope & ((meta.BRAF_class == "BRAF_WT").values)
    print(f"\n[{scope_name}] n V600E={case.sum()}, n BRAF-WT={ctrl.sum()}")
    delta = cliff_mat(X, case, ctrl)
    # sanity check against the pairwise definition for BRAF
    j = list(ge.columns).index("BRAF")
    print("vectorised delta BRAF=%.4f ; pairwise definition=%.4f" % (delta[j], cliff(X[case, j][~np.isnan(X[case, j])], X[ctrl, j][~np.isnan(X[ctrl, j])])))
    r = pd.DataFrame({"gene": ge.columns, "cliff_delta": delta}).dropna().sort_values("cliff_delta", ascending=False).reset_index(drop=True)
    r["rank"] = np.arange(1, len(r) + 1)
    r.to_csv(f"/app/analysis/tables/depmap_genomewide_rank_{scope_name.replace(' ', '_')}.csv", index=False)
    print(r.head(15).to_string())
    print(r[r.gene.isin(["BRAF", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3", "RAF1", "ARAF"])].to_string())
    # empirical null: random case sets of the same size drawn from the same scope
    null = []
    for _ in range(100):
        c = np.zeros(len(ge), bool)
        c[rng.choice(np.flatnonzero(scope.values), case.sum(), replace=False)] = True
        null.append(np.nanmax(cliff_mat(X, c, ctrl)))
    null = np.array(null)
    top = r.cliff_delta.max()
    print(f"random-split null ({len(null)} draws): max delta median={np.median(null):.3f}, 95th pct={np.quantile(null,0.95):.3f}, max={null.max():.3f}; observed top={top:.3f} ({r.gene[0]}); p(null max >= observed)={np.mean(null >= top):.4f}")
    json.dump(dict(null_max_deltas=null.tolist(), observed_top=float(top), observed_genes=r.head(5).gene.tolist()),
              open(f"/app/analysis/tables/depmap_null_{scope_name.replace(' ', '_')}.json", "w"))
