"""Harmonise + run two-sample MR for LDL-C -> CAD."""
import json

import numpy as np
import pandas as pd
from scipy import stats

inst = pd.read_csv("/app/analysis/data/ldl_instruments.tsv", sep="\t")
inst = inst.rename(columns={"rsID": "rsid", "REF": "other_allele", "ALT": "effect_allele",
                            "EFFECT_SIZE": "beta_exp", "SE": "se_exp", "pvalue": "p_exp",
                            "POOLED_ALT_AF": "eaf_exp", "N": "n_exp"})


def harmonise(exp_df, out_df, out_beta_col, out_se_col, out_ea_col, out_oa_col):
    rows = []
    for _, e in exp_df.iterrows():
        m = out_df[out_df.hm_rsid == e.rsid]
        if len(m) == 0:
            continue
        m = m.iloc[0]
        ea, oa = str(m[out_ea_col]), str(m[out_oa_col])
        beta = m[out_beta_col]
        se = m[out_se_col]
        try:
            beta = float(beta)
            se = float(se)
        except (TypeError, ValueError):
            continue
        if not np.isfinite(beta) or not np.isfinite(se) or se <= 0:
            continue
        if ea == e.effect_allele and oa == e.other_allele:
            sign = 1
        elif ea == e.other_allele and oa == e.effect_allele:
            sign = -1
        else:
            continue
        rows.append({"rsid": e.rsid, "chr": e.CHROM, "pos": e.POS_b37,
                     "ea": e.effect_allele, "oa": e.other_allele,
                     "eaf_exp": e.eaf_exp, "beta_exp": e.beta_exp, "se_exp": e.se_exp,
                     "p_exp": e.p_exp, "n_exp": e.n_exp,
                     "beta_out": sign * beta, "se_out": se, "p_out": m.get("p_value", np.nan)})
    return pd.DataFrame(rows)


def ivw(bx, by, sy):
    w = 1.0 / sy ** 2
    b = np.sum(w * bx * by) / np.sum(w * bx ** 2)
    se_fixed = np.sqrt(1.0 / np.sum(w * bx ** 2))
    q = np.sum(w * (by - b * bx) ** 2)
    df = len(bx) - 1
    p_q = 1 - stats.chi2.cdf(q, df)
    phi = max(1.0, q / df)
    se_random = se_fixed * np.sqrt(phi)
    p = 2 * stats.norm.sf(abs(b / se_random))
    return b, se_random, p, se_fixed, q, df, p_q, phi


def egger(bx, by, sy):
    w = 1.0 / sy ** 2
    X = np.vstack([np.ones_like(bx), bx]).T
    W = np.diag(w)
    XtWX = X.T @ W @ X
    cov = np.linalg.inv(XtWX)
    coef = cov @ (X.T @ W @ by)
    resid = by - X @ coef
    s2 = np.sum(w * resid ** 2) / (len(bx) - 2)
    se = np.sqrt(np.diag(cov) * max(1.0, s2))
    return coef[0], se[0], coef[1], se[1], len(bx)


def weighted_median(bx, by, sy, nboot=1000, seed=42):
    rng = np.random.default_rng(seed)
    b = by / bx
    w = (bx / sy) ** 2
    order = np.argsort(b)
    b, w = b[order], w[order]
    cw = np.cumsum(w) / np.sum(w)
    est = b[np.searchsorted(cw, 0.5)]
    boots = []
    for _ in range(nboot):
        bb = by + rng.normal(0, sy)
        b2 = bb / bx
        o2 = np.argsort(b2)
        c2 = np.cumsum(w[o2]) / np.sum(w)
        boots.append(b2[o2][np.searchsorted(c2, 0.5)])
    se = np.std(boots)
    return est, se, 2 * stats.norm.sf(abs(est / se))


results = {}
for name, path, bcol, scol, eacol, oacol in [
    ("CAD_UKB_Mbatchou", "/app/analysis/data/CAD_UKB_Mbatchou_instruments.tsv", "hm_beta", "standard_error", "hm_effect_allele", "hm_other_allele"),
    ("CAD_Nelson2017", "/app/analysis/data/CAD_Nelson2017_instruments.tsv", "logor", "standard_error", "effect_allele", "other_allele"),
]:
    out = pd.read_csv(path, sep="\t", low_memory=False)
    h = harmonise(inst, out, bcol, scol, eacol, oacol)
    h.to_csv("/app/analysis/data/mr_harmonised_%s.tsv" % name, sep="\t", index=False)
    bx = h.beta_exp.values
    by = h.beta_out.values
    sy = h.se_out.values
    F = (bx / h.se_exp.values) ** 2
    b, se, p, se_fix, q, df, p_q, phi = ivw(bx, by, sy)
    wm_b, wm_se, wm_p = weighted_median(bx, by, sy)
    i0, i0se, eb, ebse, n = egger(bx, by, sy)
    res = {
        "outcome": name, "n_snps": int(len(h)),
        "mean_F": float(np.mean(F)), "min_F": float(np.min(F)),
        "ivw_beta": float(b), "ivw_se": float(se), "ivw_p": float(p),
        "ivw_se_fixed": float(se_fix), "Q": float(q), "Q_df": int(df), "Q_p": float(p_q),
        "wm_beta": float(wm_b), "wm_se": float(wm_se), "wm_p": float(wm_p),
        "egger_beta": float(eb), "egger_se": float(ebse),
        "egger_p": float(2 * stats.norm.sf(abs(eb / ebse))),
        "egger_intercept": float(i0), "egger_intercept_se": float(i0se),
        "egger_intercept_p": float(2 * stats.norm.sf(abs(i0 / i0se))),
        "OR_per_SD_LDL": float(np.exp(b)), "OR_CI": [float(np.exp(b - 1.96 * se)), float(np.exp(b + 1.96 * se))],
    }
    results[name] = res
    print(json.dumps(res, indent=1), flush=True)

json.dump(results, open("/app/analysis/out/mr_ldl_to_cad.json", "w"), indent=1)
