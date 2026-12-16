"""Shared helpers and curated gene sets (curated from gene function knowledge;
not imported from KEGG/Reactome/STRING/Open Targets)."""
import numpy as np
import pandas as pd
from scipy import stats

GENE_SETS = {
    # poly(ADP-ribose) writers / readers / erasers
    "PAR_machinery": ["PARP1","PARP2","PARP3","PARP9","PARP10","PARP12","PARP14",
                      "PARG","HPF1","APLF","ARH1","MACROD1","MACROD2","OARD1"],
    # proteins that recruit / co-activate PARP1 at single-strand breaks
    "PARP1_repair_partners": ["XRCC1","LIG3","APEX1","POLB","NBN","PNKP","TDP1"],
    # parthanatos effectors (PARP1 omitted to keep the set independent of PARP1 itself)
    "parthanatos": ["AIFM1","MIF","ENDOG","RIPK1","RIPK3","MLKL"],
    "inflammasome_pyroptosis": ["NLRP3","PYCARD","CASP1","GSDMD","IL1B","IL18",
                                "AIM2","CASP4","CASP5","NLRC4"],
    "innate_sensing_IFN": ["DDX58","IFIH1","TLR3","TLR7","MAVS","TBK1","IRF3","IRF7",
                           "IRF9","STAT1","STAT2","IFNB1","IFNL1","IFNL2","IFNL3",
                           "IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2",
                           "OAS3","RSAD2","USP18","BST2","EIF2AK2","IFI6","IFI44L","XAF1"],
    "NFkB_cytokines": ["IL6","TNF","CXCL8","CXCL10","CCL2","CCL3","CCL4","CCL5",
                       "NFKB1","NFKBIA","NFKB2","RELB","ICAM1","IL1A","CXCL1","CXCL2","SOD2"],
    "apoptosis": ["BAX","BAK1","CASP3","CASP9","BCL2","BCL2L1","TP53","CYCS","APAF1"],
    "necroptosis": ["RIPK1","RIPK3","MLKL"],
    # negative control: genes not expected to respond to infection
    "housekeeping": ["ACTB","GAPDH","TUBB","RPLP0","PPIA","HPRT1","TBP","SDHA",
                     "UBC","PGK1","RPL13A","YWHAZ"],
}

# markers used to adjust whole-blood / PBMC associations for leucocyte composition
BLOOD_CELL_MARKERS = {
    "neutrophil": ["FCGR3B","S100A8","S100A9","ELANE","CSF3R"],
    "monocyte":   ["CD14","LYZ","S100A12","VCAN"],
    "T_cell":     ["CD3D","CD3E","IL7R","CD2"],
    "B_cell":     ["CD79A","MS4A1","CD19"],
    "NK_cell":    ["NKG7","GNLY","KLRD1"],
    "platelet":   ["PPBP","PF4","GP9"],
}


def cpm_log(counts):
    """log2 counts per million (+1)"""
    lib = counts.sum(axis=0)
    return np.log2(counts / lib * 1e6 + 1)


def module_score(expr_log, genes, zcap=2.0):
    """Mean of per-gene z-scores (genes z-scored across the samples supplied).
    expr_log: genes x samples (log scale)."""
    g = [x for x in genes if x in expr_log.index]
    sub = expr_log.loc[g]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0)
    z = z.clip(-zcap, zcap)
    return z.mean(axis=0, skipna=True), g


def competitive_test(expr_log, genes, group, n_perm=2000, seed=0):
    """Compare the module's group difference with that of random gene sets of the
    same size drawn from the same expressed background (empirical p, z)."""
    rng = np.random.default_rng(seed)
    group = np.asarray(group).astype(bool)
    score, used = module_score(expr_log, genes)
    # background: genes detected in all/most samples
    bg = [x for x in expr_log.index if (expr_log.loc[x] > 0).mean() > 0.8]
    obs = score[group].mean() - score[~group].mean()
    t_obs = stats.ttest_ind(score[group], score[~group], equal_var=False).statistic
    null = np.empty(n_perm)
    for i in range(n_perm):
        r = rng.choice(bg, size=len(used), replace=False)
        s, _ = module_score(expr_log, r)
        null[i] = stats.ttest_ind(s[group], s[~group], equal_var=False).statistic
    p = (np.sum(np.abs(null) >= abs(t_obs)) + 1) / (n_perm + 1)
    z = (t_obs - null.mean()) / null.std()
    d = (score[group].mean() - score[~group].mean()) / np.sqrt(
        ((score[group].var(ddof=1) * (group.sum() - 1) + score[~group].var(ddof=1) * ((~group).sum() - 1))
         / (len(score) - 2)))
    return dict(n_genes=len(used), mean_test=score[group].mean(), mean_ref=score[~group].mean(),
                cohens_d=d, t=t_obs, p_perm=p, null_z=z)


def parse_gsm(path):
    """Parse GEO 'targ=gsm&form=text' output into a DataFrame (one row per sample)."""
    rows, cur = [], None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("^SAMPLE"):
            if cur:
                rows.append(cur)
            cur = {"gsm": line.split("=")[1].strip()}
        elif line.startswith("!Sample_") and cur is not None:
            k, v = line.split("=", 1)
            k = k.replace("!Sample_", "").strip()
            v = v.strip()
            if k == "characteristics_ch1":
                ck, cv = v.split(":", 1)
                cur[ck.strip()] = cv.strip()
            else:
                cur[k] = v
    if cur:
        rows.append(cur)
    return pd.DataFrame(rows).set_index("gsm")
