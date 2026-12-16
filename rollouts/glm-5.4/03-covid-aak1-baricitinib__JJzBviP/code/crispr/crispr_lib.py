"""Minimal, transparent re-implementation of a MAGeCK-style RRA screen analysis.

Steps per contrast:
  1. median-ratio normalisation of raw sgRNA counts across the samples of the contrast
  2. sgRNA log2 fold change (treatment mean - control mean of log2(normalised+0.5))
  3. gene score = mean sgRNA LFC of the gene
  4. empirical null for the gene score built from NON-TARGETING control sgRNAs, matched for
     the number of sgRNAs per gene (z-score)
  5. RRA: sgRNA empirical p-values from the NTC LFC distribution, combined with the
     beta-distribution RRA statistic; Benjamini-Hochberg FDR over genes
"""
import numpy as np, pandas as pd
from scipy import stats

def normalise(df):
    x = df.values.astype(float)
    g = np.exp(np.nanmean(np.log(x + 1), axis=1))
    sf = np.nanmedian((x + 0.1) / g[:, None], axis=0)
    return np.log2(x / sf + 0.5)

def run(counts, genes, ntc_mask, treat, ctrl, min_ctrl_lfc=None, n_boot=2000, seed=1):
    global LAST_FILTER
    """counts: DataFrame guides x samples; genes: array of gene labels; ntc_mask: bool array."""
    counts = counts.astype(float)
    allc = list(dict.fromkeys(list(treat) + list(ctrl)))
    lg = pd.DataFrame(normalise(counts[allc]), columns=allc, index=counts.index)
    lfc = lg[treat].mean(1) - lg[ctrl].mean(1)
    # drop guides with a weak baseline in the control samples (min raw control count < 30) or missing values
    # threshold = quarter of the median control count per guide (floor of 10 reads), so that it adapts to sequencing depth
    thr = max(10, 0.25 * float(np.nanmedian(counts[ctrl].mean(1))))
    low = (counts[ctrl].mean(1) < thr) | counts[allc].isna().any(axis=1)
    lfc = lfc.where(~low)
    LAST_FILTER = dict(thr=thr, kept=int((~low).sum()), total=int(len(low)), ntc_kept=int(ntc_mask.__len__()))
    genes = pd.Series(np.asarray(genes), index=counts.index)
    ntc = np.asarray(ntc_mask)
    ntc_lfc = lfc.values[ntc]; ntc_lfc = ntc_lfc[~np.isnan(ntc_lfc)]
    # keep guides with a baseline: mean normalised control count >= 20 (on raw scale approx via lg)
    base = np.log2(counts[ctrl].mean(1) + 0.5)
    rng = np.random.default_rng(seed)
    rows = []
    keepg = ~ntc & lfc.notna().values
    gl = pd.Series(np.asarray(genes)[keepg], index=lfc.index[keepg])
    for g, idx in gl.groupby(gl).groups.items():
        if len(idx) < 2: continue
        v = lfc.loc[idx].values; v = v[~np.isnan(v)]
        if len(v) < 2: continue
        k = len(v)
        score = v.mean()
        null = ntc_lfc[rng.integers(0, len(ntc_lfc), size=(n_boot, k))].mean(1)
        z = (score - null.mean()) / null.std()
        pz = 2 * stats.norm.sf(abs(z))
        # RRA on empirical sgRNA p-values; ENRICHMENT of guides in surviving/infected cells = host dependency,
        # so the one-sided RRA tests the positive (enrichment) direction.
        p = (1 + np.array([(ntc_lfc >= vi).sum() for vi in v])) / (1 + len(ntc_lfc))
        ps = np.sort(p); i = np.arange(1, k + 1)
        rra = stats.beta.cdf(ps, i, k - i + 1).min()
        rows.append((g, k, score, z, pz, rra, np.median(v)))
    res = pd.DataFrame(rows, columns=['gene', 'n_guides', 'score', 'z', 'p_z', 'p_rra', 'median_lfc']).set_index('gene')
    res['fdr_rra'] = bh(res.p_rra.values)
    res['fdr_z'] = bh(res.p_z.values)
    res['rank'] = res.score.rank().astype(int)      # 1 = most depleted
    res['n_genes'] = len(res)
    return res, lfc, ntc_lfc

def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(p); r = p[o] * n / (np.arange(n) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; out = np.empty(n); out[o] = np.clip(r, 0, 1); return out

REF = ['AAK1','ACE2','CTSL','TMPRSS2','NPC1','RAB7A','HSPA5','LY6E','TYMP3','GAK','AP2M1','AP2S1','CLTC','JAK1','JAK2','IFNAR1','SCARB1','AXL','FURIN','CTSB','CTSS','TMPRSS11D','SLC6A19','ZNF165'] 
def reference(res, extra=()):
    genes = [g for g in list(REF) + list(extra) if g in res.index]
    return res.loc[genes]
