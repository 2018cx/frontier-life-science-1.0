import json, os
import numpy as np, pandas as pd
from scipy import stats
from agilent import read_agilent, quantile_log2

sel = pd.read_csv("gse47460_selected.csv")
sel = sel[sel.file.apply(lambda f: os.path.exists("raw47460/"+f) and os.path.getsize("raw47460/"+f) > 0)].copy()
print("usable samples:", sel.shape[0], "| platforms:", sel.array.value_counts().to_dict())

# genome-wide RefSeq -> symbol map from Ensembl BioMart
bm = pd.read_csv("biomart_refseq.tsv", sep="\t", header=0, names=["ensg","symbol","refseq"])
bm = bm.dropna(subset=["refseq"])
ref2gene = {}
for _, r in bm.iterrows():
    if isinstance(r.symbol, str) and r.symbol.strip():
        ref2gene.setdefault(r.refseq.split(".")[0], set()).add(r.symbol)

def probe_map_from_file(path):
    d = read_agilent(path)
    p2g, p2r = {}, {}
    for _, r in d[d.control == 0].iterrows():
        base = r.sysname.split(".")[0]
        if base in ref2gene:
            p2g[r.probe] = sorted(ref2gene[base]); p2r[r.probe] = base
    return p2g, p2r

def platform_matrix(sub):
    frames = {}
    for f in sub.file:
        d = read_agilent("raw47460/"+f)
        d = d[(d.control == 0) & (d.signal > 0)].drop_duplicates("probe")
        frames[f] = d.set_index("probe")["signal"]
    return quantile_log2(pd.DataFrame(frames))

results_gene, chosen_probes = {}, {}
for platform, sub in sel.groupby("array"):
    norm = platform_matrix(sub)
    p2g, p2r = probe_map_from_file("raw47460/"+sub.file.iloc[0])
    means = norm.mean(axis=1)
    chosen = {}
    for probe, genes in p2g.items():
        if probe not in means.index:
            continue
        for g in genes:
            if g not in chosen or means[probe] > means[chosen[g]]:
                chosen[g] = probe
    gmat = pd.DataFrame({g: norm.loc[p] for g, p in chosen.items()})
    results_gene[platform] = (sub.set_index("file"), gmat)
    chosen_probes[platform] = {g: (p, p2r.get(p)) for g, p in chosen.items()}
    print(platform, "probes", norm.shape[0], "-> genes", gmat.shape[1],
          "| TNIK:", chosen_probes[platform].get("TNIK"))

zs, metas = [], []
for platform, (meta, gmat) in results_gene.items():
    z = (gmat - gmat.mean()) / gmat.std(ddof=0)
    zs.append(z); metas.append(meta)
Z = pd.concat(zs, axis=0); M = pd.concat(metas, axis=0).loc[Z.index].copy()
M["is_ipf"] = M.disease.eq("interstitial lung disease").astype(int)
print("merged:", Z.shape, "IPF:", M.is_ipf.sum(), "control:", (1-M.is_ipf).sum())
ipf = M.index[M.is_ipf == 1]; ctl = M.index[M.is_ipf == 0]

pvals, effects = {}, {}
for g in Z.columns:
    a, b = Z.loc[ipf, g].dropna(), Z.loc[ctl, g].dropna()
    t, p = stats.ttest_ind(a, b, equal_var=False)
    pvals[g] = p; effects[g] = a.mean() - b.mean()
pvals = pd.Series(pvals); effects = pd.Series(effects)
fdr = pd.Series(stats.false_discovery_control(pvals.values, method="bh"), index=pvals.index)
rank = pvals.rank(method="min")

def perm_p(g, n=5000, seed=11):
    rng = np.random.default_rng(seed)
    x = Z[g].values; lab = M.is_ipf.values
    obs = x[lab == 1].mean() - x[lab == 0].mean()
    cnt = 0
    for _ in range(n):
        perm = rng.permutation(lab)
        d = x[perm == 1].mean() - x[perm == 0].mean()
        cnt += abs(d) >= abs(obs) - 1e-12
    return (cnt + 1) / (n + 1)

panel = ["TNIK","ACTA2","COL1A1","COL1A2","COL3A1","FN1","TAGLN","SERPINE1","CTGF","MMP7",
         "TGFB1","VIM","CDH2","SPP1","PDGFB","EPCAM","PECAM1","PTPRC"]
rows = []
for g in panel:
    if g not in Z.columns:
        continue
    a, b = Z.loc[ipf, g].dropna(), Z.loc[ctl, g].dropna()
    u, pmw = stats.mannwhitneyu(a, b, alternative="two-sided")
    lf = []
    for platform, (meta, gmat) in results_gene.items():
        if g in gmat.columns:
            ii = meta.index[meta.disease == "interstitial lung disease"]
            cc = meta.index[meta.disease == "control"]
            lf.append(gmat.loc[ii, g].mean() - gmat.loc[cc, g].mean())
    rows.append((g, round(effects[g], 3), round(pvals[g], 3), round(perm_p(g), 4),
                 round(pmw, 4), round(float(fdr[g]), 4), int(rank[g]), len(Z.columns),
                 round(2 ** np.mean(lf), 3), round(np.mean(lf), 3)))
res = pd.DataFrame(rows, columns=["gene","z_diff_IPF_ctrl","welch_p","perm_p","MWU_p","BH_FDR",
                                  "pvalue_rank","n_genes_tested","fold_change","log2FC_avg_platforms"]).sort_values("welch_p")
print(res.to_string(index=False))
res.to_csv("gse47460_disease_results.csv", index=False)

# TNIK is only represented on the 60K platform -> restrict TNIK analyses to measured samples
measured = Z["TNIK"].notna()
print("TNIK measured samples:", int(measured.sum()), "| IPF:", int((M.is_ipf & measured).sum()),
      "| control:", int(((1-M.is_ipf).astype(bool) & measured).sum()))
ipf_meta = M[M.is_ipf == 1].copy()
for par in ["dlco", "fvc"]:
    v = pd.to_numeric(ipf_meta[par], errors="coerce")
    ok = v.notna() & Z.loc[ipf_meta.index, "TNIK"].notna().values
    x = Z.loc[ipf_meta.index[ok], "TNIK"]
    rho, p = stats.spearmanr(x, v[ok])
    print(f"TNIK vs {par} in IPF: n={ok.sum()} Spearman rho={rho:.3f} p={p:.2e}")
# pipeline validation: MMP7 (fibrosis marker) should anti-correlate with DLCO
v = pd.to_numeric(ipf_meta["dlco"], errors="coerce")
ok = v.notna() & Z.loc[ipf_meta.index, "MMP7"].notna().values
rho_m, p_m = stats.spearmanr(Z.loc[ipf_meta.index[ok], "MMP7"], v[ok])
print(f"MMP7 vs DLCO in IPF (control): n={ok.sum()} rho={rho_m:.3f} p={p_m:.2e}")

def partial_spearman(y, x, covars):
    from numpy.linalg import lstsq
    D = pd.DataFrame({"y": y, "x": x}).join(covars).dropna()
    C = pd.get_dummies(D.drop(columns=["y", "x"]), drop_first=True, dtype=float)
    C = np.column_stack([np.ones(len(C)), C.values])
    ry = D.y.values - C @ lstsq(C, D.y.values, rcond=None)[0]
    rx = D.x.values - C @ lstsq(C, D.x.values, rcond=None)[0]
    r, p = stats.spearmanr(ry, rx)
    return r, p, len(D)
cov = pd.DataFrame({"age": pd.to_numeric(ipf_meta.age, errors="coerce"),
                    "sex": ipf_meta.sex, "platform": ipf_meta.array}, index=ipf_meta.index)
r, p, n = partial_spearman(Z.loc[ipf_meta.index, "TNIK"], pd.to_numeric(ipf_meta.dlco, errors="coerce"), cov)
print(f"partial Spearman TNIK~DLCO | age+sex+platform: rho={r:.3f} p={p:.2e} n={n}")

M2 = M.join(pd.to_numeric(M.dlco, errors="coerce").rename("dlco_n"))
M2 = M2[measured]
dl = M2.dlco_n[M2.is_ipf == 1].dropna()
ter = pd.qcut(dl, 3, labels=[1, 2, 3])
M2["ord"] = 0
M2.loc[ter.index, "ord"] = ter.astype(int).values + 1
print(M2.groupby("ord", observed=True).size().to_string())
rho2, p2 = stats.spearmanr(Z.loc[M2.index, "TNIK"], M2.ord)
print(f"trend control -> IPF DLCO tertiles (3=worst): rho={rho2:.3f} p={p2:.2e}")
print("TNIK mean z by group:\n", Z.loc[M2.index, "TNIK"].groupby(M2.ord).mean().round(3).to_string())
allcov = pd.DataFrame({"age": pd.to_numeric(M.age, errors="coerce"), "sex": M.sex, "platform": M.array}, index=M.index)
r3, p3, n3 = partial_spearman(Z["TNIK"], M.is_ipf, allcov)
print(f"TNIK~IPF partial Spearman | age+sex+platform: rho={r3:.3f} p={p3:.2e} n={n3}")
Z.to_csv("gse47460_gene_zscores.csv"); M.to_csv("gse47460_sample_metadata.csv")
