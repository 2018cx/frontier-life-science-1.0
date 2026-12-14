import glob, os, re, itertools
import numpy as np, pandas as pd
from scipy import stats

files = sorted(glob.glob("gse52463/GSM*.genes.txt"))
counts = {}
for f in files:
    name = re.search(r"_(IPF\d|Norm\d)\.genes\.txt", f).group(1)
    d = pd.read_csv(f, sep="\t", header=None, names=["ensg", "count"], index_col=0)
    counts[name] = d["count"]
cnt = pd.DataFrame(counts)
cnt = cnt[~cnt.index.str.contains("_PAR_", na=False)]
print("raw count matrix:", cnt.shape)

def tmm_factors(counts, ref=None, m_trim=0.3, a_trim=0.05):
    lib = counts.sum(axis=0)
    if ref is None:
        uq = counts.apply(lambda c: np.percentile(c[c > 0], 75))
        ref = (np.log(uq) - np.log(uq).median()).abs().idxmin()
    factors = {}
    for s in counts.columns:
        if s == ref:
            factors[s] = 1.0; continue
        x, y = counts[s].values, counts[ref].values
        keep = (x > 0) & (y > 0)
        x, y = x[keep], y[keep]
        obs_p, obs_p_ref = x / x.sum(), y / y.sum()
        M = np.log2(obs_p / obs_p_ref)
        A = 0.5 * np.log2(obs_p * obs_p_ref)
        w = (1.0 - obs_p) / x / lib[s] + (1.0 - obs_p_ref) / y / lib[ref]
        ranks_M, ranks_A = pd.Series(M).rank().values, pd.Series(A).rank().values
        n = len(M); lo_m = n * m_trim; lo_a = n * a_trim
        sel = (ranks_M > lo_m) & (ranks_M <= n - lo_m) & (ranks_A > lo_a) & (ranks_A <= n - lo_a) & (w > 0)
        factors[s] = 2 ** (np.sum(w[sel] * M[sel]) / np.sum(w[sel]))
    f = pd.Series(factors)
    return f / np.exp(np.log(f).mean())

nf = tmm_factors(cnt)
print("TMM factors:", np.round(nf.values, 3))
eff_lib = cnt.sum(axis=0) * nf
cpm = cnt.div(eff_lib, axis=1) * 1e6
keep = (cpm > 1).sum(axis=1) >= 7
logcpm = np.log2(cpm.loc[keep] + 0.5)
print("genes after filter:", logcpm.shape[0])

ipf = [c for c in logcpm.columns if c.startswith("IPF")]
norm = [c for c in logcpm.columns if c.startswith("Norm")]
grp = np.array(["IPF"] * len(ipf) + ["Norm"] * len(norm))
mat = logcpm[ipf + norm]

panel = pd.read_csv("gse52463/panel_ensg.tsv", sep="\t").drop_duplicates("HGNC symbol").set_index("HGNC symbol")["Gene stable ID"].to_dict()
rows = []
rng = np.random.default_rng(1)
allp = []
for gene in mat.index:
    a, b = mat.loc[gene, ipf].values, mat.loc[gene, norm].values
    t, p = stats.ttest_ind(a, b, equal_var=False)
    allp.append(p)
allp = np.array(allp)
fdr = stats.false_discovery_control(np.where(np.isnan(allp), 1, allp), method="bh")
fdr_map = dict(zip(mat.index, fdr))
for g, ensg in panel.items():
    if ensg not in mat.index:
        rows.append((g, ensg, np.nan, np.nan, np.nan, np.nan, np.nan)); continue
    a, b = mat.loc[ensg, ipf].values, mat.loc[ensg, norm].values
    t, p = stats.ttest_ind(a, b, equal_var=False)
    obs_diff = a.mean() - b.mean()
    # exact permutation (all 6435 partitions)
    vals = mat.loc[ensg].values
    combos = list(itertools.combinations(range(len(vals)), len(ipf)))
    pdiff = np.array([vals[list(c)].mean() - vals[[i for i in range(len(vals)) if i not in c]].mean() for c in combos])
    pperm = (np.abs(pdiff) >= abs(obs_diff) - 1e-12).mean()
    rows.append((g, ensg, round(2 ** obs_diff, 3), round(obs_diff, 3), round(float(p), 5),
                 round(float(pperm), 4), round(float(fdr_map[ensg]), 4)))
res = pd.DataFrame(rows, columns=["gene", "ensg", "FC_IPF_norm", "log2FC", "welch_p", "permutation_p", "BH_FDR"]).sort_values("welch_p")
print(res.to_string(index=False))
res.to_csv("gse52463_gene_results.csv", index=False)

tnik = panel["TNIK"]
rank = (mat.median(axis=1).rank(ascending=False))[tnik]
print("\nTNIK median-expression rank: %d of %d (top %.1f%%)" % (rank, len(mat), 100*rank/len(mat)))
print("TNIK per-sample log2CPM:\n", mat.loc[tnik].round(3).to_string())
mat.to_csv("gse52463_logcpm_filtered.csv")
