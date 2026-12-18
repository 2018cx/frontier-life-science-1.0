#!/usr/bin/env python3
"""TNIK association with IPF lung tissue, fibrosis severity, and fibroblast activation.

Datasets (public GEO supplementary / series matrices):
- GSE150910 gene-level kallisto counts: IPF n=103, control n=103, CHP n=82 whole lung.
  Phenotypes from family SOFT: diagnosis, sex, age, ever_smoked, MUC5B rs35705950, batch.
- GSE32537 Affymetrix HuGene-1_0-st (GPL6244) whole lung. Phenotypes include FVC % predicted
  and DLCO % predicted. TNIK probe 8092095 from GPL6244.annot.
- GSE242408 raw counts: IPF lung fibroblasts, scrambled siRNA, control vs TGF-beta (3 donors).

No external differential-expression result is imported. Statistics are computed here.
"""
import gzip
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

RAW = Path("/app/data/raw")
OUT = Path("/app/analysis/tables")
FIG = Path("/app/analysis/figures")
OUT.mkdir(parents=True, exist_ok=True)

FIBROTIC_MARKERS = ["COL1A1", "COL1A2", "COL3A1", "ACTA2", "FN1", "POSTN", "CTHRC1", "TGFB1", "MMP7", "SPP1", "MUC5B", "SERPINE1"]
CONTROL_GENES = ["GAPDH", "ACTB", "B2M", "RPLP0"]  # housekeeping, not expected to track fibrosis as strongly


def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if mask.sum() == 0:
        return out
    _, q, _, _ = multipletests(p[mask], method="fdr_bh")
    out[mask] = q
    return out


def cliffs_delta(x, y):
    """Effect size: P(x>y) - P(x<y). Positive means x larger than y."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    # efficient via ranks
    # for n~100 brute is fine
    diff = x[:, None] - y[None, :]
    return float((np.sum(diff > 0) - np.sum(diff < 0)) / diff.size)


def hedges_g(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    nx, ny = len(x), len(y)
    vx, vy = x.var(ddof=1), y.var(ddof=1)
    sp = math.sqrt(((nx - 1) * vx + (ny - 1) * vy) / (nx + ny - 2))
    if sp == 0:
        return float("nan")
    g = (x.mean() - y.mean()) / sp
    J = 1 - 3 / (4 * (nx + ny) - 9)
    return float(J * g)


def load_gse150910():
    # phenotypes
    samples = []
    cur = None
    with gzip.open(RAW / "GSE150910_family.soft.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("^SAMPLE"):
                if cur:
                    samples.append(cur)
                cur = {"gsm": line.split("=", 1)[1].strip()}
            elif cur is not None and line.startswith("!Sample_title"):
                cur["title"] = line.split("=", 1)[1].strip()
            elif cur is not None and line.startswith("!Sample_characteristics_ch1"):
                val = line.split("=", 1)[1].strip()
                if ":" in val:
                    k, v = val.split(":", 1)
                    cur[k.strip()] = v.strip()
            elif line.startswith("!sample_table_begin"):
                break
    if cur:
        samples.append(cur)
    meta = pd.DataFrame(samples)
    # counts: samples are title-like chp_1 not GSM. header is symbol + sample titles
    counts = pd.read_csv(RAW / "GSE150910_gene-level_count_file.csv.gz", index_col=0)
    # some values may be float-like strings
    counts = counts.apply(pd.to_numeric, errors="coerce")
    print("counts", counts.shape, "meta", meta.shape, "meta cols", list(meta.columns))
    print(meta["diagnosis"].value_counts().to_dict())
    # align: column names should match titles
    print("count cols example", list(counts.columns[:5]))
    print("titles example", meta["title"].head().tolist())
    missing = [c for c in counts.columns if c not in set(meta["title"])]
    print("count cols missing from meta", len(missing))
    meta = meta.set_index("title").loc[counts.columns]
    return counts, meta


def cpm(counts):
    lib = counts.sum(axis=0)
    return counts.div(lib, axis=1) * 1e6


def log_cpm(counts, prior=0.5):
    lib = counts.sum(axis=0)
    return np.log2((counts + prior) / (lib + prior * counts.shape[0]) * 1e6)


def gene_row_tests(expr, meta, genes, group_a, group_b, label):
    """expr is genes x samples log expression. Compare group_a vs group_b (a minus b)."""
    rows = []
    a_mask = meta["diagnosis"].values == group_a
    b_mask = meta["diagnosis"].values == group_b
    # covariates for OLS on the two groups
    sub = meta.loc[a_mask | b_mask].copy()
    y_index = sub.index
    # design
    sub["ipf"] = (sub["diagnosis"] == group_a).astype(float)
    sub["sex_m"] = (sub["Sex"].str.lower() == "male").astype(float)
    sub["age"] = pd.to_numeric(sub["age"], errors="coerce")
    sub["smoke"] = (sub["ever_smoked"].str.lower() == "yes").astype(float)
    # MUC5B: GT/TT vs GG
    sub["muc5b_t"] = sub["rs35705950_genotype"].isin(["GT", "TT", "TG"]).astype(float)
    # batch as categorical dummies, drop first
    batches = pd.get_dummies(sub["batch"], prefix="b", drop_first=True, dtype=float)
    design_cols_base = ["ipf", "sex_m", "age", "smoke", "muc5b_t"]
    X = pd.concat([sub[design_cols_base], batches], axis=1)
    X = sm.add_constant(X)
    # drop rows with NA age
    ok = X.notna().all(axis=1) & sub["age"].notna()
    X = X.loc[ok]
    for g in genes:
        if g not in expr.index:
            rows.append({"contrast": label, "gene": g, "present": False})
            continue
        vals = expr.loc[g, y_index].astype(float)
        a = vals[sub["diagnosis"].values == group_a].values
        b = vals[sub["diagnosis"].values == group_b].values
        # Mann-Whitney (two-sided), Hedges g, Cliff
        # scipy mannwhitneyu
        try:
            u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        except ValueError:
            u, p = np.nan, np.nan
        rec = {
            "contrast": label,
            "gene": g,
            "present": True,
            "n_a": int(np.isfinite(a).sum()),
            "n_b": int(np.isfinite(b).sum()),
            "median_a": float(np.nanmedian(a)),
            "median_b": float(np.nanmedian(b)),
            "mean_a": float(np.nanmean(a)),
            "mean_b": float(np.nanmean(b)),
            "log2fc_mean": float(np.nanmean(a) - np.nanmean(b)),
            "hedges_g": hedges_g(a[np.isfinite(a)], b[np.isfinite(b)]),
            "cliffs_delta": cliffs_delta(a[np.isfinite(a)], b[np.isfinite(b)]),
            "mannwhitney_p": float(p),
        }
        # OLS
        y = vals.loc[X.index].astype(float)
        try:
            fit = sm.OLS(y.values, X.values).fit()
            # ipf is column 1 if const is 0
            names = list(X.columns)
            i = names.index("ipf")
            rec["ols_coef_log2"] = float(fit.params[i])
            rec["ols_se"] = float(fit.bse[i])
            rec["ols_p"] = float(fit.pvalues[i])
            rec["ols_n"] = int(fit.nobs)
            rec["ols_r2"] = float(fit.rsquared)
        except Exception as e:
            rec["ols_error"] = str(e)
        rows.append(rec)
    return pd.DataFrame(rows)


def genomewide_screen(expr, meta, group_a="ipf", group_b="control"):
    """Mann-Whitney genome-wide on genes with mean count >= 10 in either group, for calibration."""
    a_mask = (meta["diagnosis"] == group_a).values
    b_mask = (meta["diagnosis"] == group_b).values
    # use logcpm
    A = expr.values[:, a_mask]
    B = expr.values[:, b_mask]
    # vectorized MW via normal approximation on ranks is heavy; do gene filter then loop in numpy
    # To keep runtime reasonable, rank-based using scipy on a filtered set:
    mean_a = np.nanmean(A, axis=1)
    mean_b = np.nanmean(B, axis=1)
    keep = (mean_a > 0) | (mean_b > 0)  # logcpm can be negative; use finite
    # better filter on detection: variance
    keep = np.isfinite(mean_a) & np.isfinite(mean_b)
    idx = np.where(keep)[0]
    print("testing genes", len(idx))
    p = np.empty(len(idx))
    gstat = np.empty(len(idx))
    # brute MW is slow for 20k x 100. Use normal approximation of Wilcoxon via ranks of concatenated? 
    # scipy.stats.mannwhitneyu is C-backed and 20k * 200 is acceptable (few seconds to a minute).
    for k, i in enumerate(idx):
        aa = A[i]
        bb = B[i]
        # hedges g
        gstat[k] = hedges_g(aa, bb)
        try:
            p[k] = stats.mannwhitneyu(aa, bb, alternative="two-sided").pvalue
        except Exception:
            p[k] = np.nan
        if k % 5000 == 0:
            print("  ", k)
    q = bh(p)
    genes = expr.index.to_numpy()[idx]
    df = pd.DataFrame({"gene": genes, "hedges_g_ipf_minus_ctrl": gstat, "mw_p": p, "mw_fdr": q})
    df = df.sort_values("mw_p")
    return df


def severity_models(expr_gene, meta, gene_name):
    """Within IPF (and all fibrotic) correlate TNIK with FVC and DLCO, adjusted."""
    rows = []
    return rows


def analyze_150910(counts, meta):
    # library sizes
    lib = counts.sum(axis=0)
    meta = meta.copy()
    meta["libsize"] = lib.values
    logc = log_cpm(counts)
    genes = ["TNIK"] + FIBROTIC_MARKERS + CONTROL_GENES
    # focused tests
    df_ipf = gene_row_tests(logc, meta, genes, "ipf", "control", "IPF_vs_control")
    df_chp = gene_row_tests(logc, meta, genes, "chp", "control", "CHP_vs_control")
    df_ipf_chp = gene_row_tests(logc, meta, ["TNIK"] + FIBROTIC_MARKERS[:6], "ipf", "chp", "IPF_vs_CHP")
    focused = pd.concat([df_ipf, df_chp, df_ipf_chp], ignore_index=True)
    focused.to_csv(OUT / "gse150910_focused_tests.csv", index=False)
    print(focused[focused.gene == "TNIK"].T)

    # genome-wide for rank of TNIK
    gw = genomewide_screen(logc, meta, "ipf", "control")
    gw.to_csv(OUT / "gse150910_ipf_vs_control_mw.csv.gz", index=False, compression="gzip")
    tnik = gw[gw.gene == "TNIK"].iloc[0]
    rank = int((gw["mw_p"] < tnik["mw_p"]).sum() + 1)
    # also rank by absolute effect among FDR<0.05
    sig = gw[gw.mw_fdr < 0.05]
    print("TNIK genomewide", tnik.to_dict(), "rank_by_p", rank, "of", len(gw), "n_fdr05", len(sig))
    # effect rank
    gw2 = gw.reindex(gw.hedges_g_ipf_minus_ctrl.abs().sort_values(ascending=False).index)
    rank_g = int(np.where(gw2.gene.values == "TNIK")[0][0] + 1)
    print("rank by |g|", rank_g)

    # severity proxy: within IPF, correlation of TNIK with a fibrosis eigengene from markers
    ipf_samples = meta.index[meta.diagnosis == "ipf"]
    ctrl_samples = meta.index[meta.diagnosis == "control"]
    markers = [g for g in ["COL1A1", "COL3A1", "ACTA2", "FN1", "POSTN", "CTHRC1", "MMP7", "SPP1"] if g in logc.index]
    M = logc.loc[markers, ipf_samples].T
    # z-score within IPF
    Z = (M - M.mean()) / M.std(ddof=1)
    # first PC
    U, S, Vt = np.linalg.svd(Z.values, full_matrices=False)
    pc1 = U[:, 0] * S[0]
    # orient so it correlates positively with COL1A1
    if np.corrcoef(pc1, Z["COL1A1"])[0, 1] < 0:
        pc1 = -pc1
        Vt = -Vt
    tnik_ipf = logc.loc["TNIK", ipf_samples].astype(float).values
    rho, p = stats.spearmanr(tnik_ipf, pc1)
    # partial via rank residual: residualize ranks on age, sex, smoke
    sub = meta.loc[ipf_samples].copy()
    sub["age"] = pd.to_numeric(sub["age"], errors="coerce")
    sub["sex_m"] = (sub["Sex"].str.lower() == "male").astype(float)
    sub["smoke"] = (sub["ever_smoked"].str.lower() == "yes").astype(float)
    X = sm.add_constant(sub[["age", "sex_m", "smoke"]].astype(float))
    ok = X.notna().all(axis=1).values
    def resid(y):
        fit = sm.OLS(y[ok], X.values[ok]).fit()
        r = np.full_like(y, np.nan, dtype=float)
        r[np.where(ok)[0]] = fit.resid
        return r
    r_t = resid(tnik_ipf)
    r_p = resid(pc1)
    rho_p, p_p = stats.spearmanr(r_t[ok], r_p[ok])
    # also pearson on residuals
    pr, pp = stats.pearsonr(r_t[ok], r_p[ok])
    # marker correlations individually within IPF and within control (negative control: should be weaker if disease-linked)
    corr_rows = []
    for cohort, samples in [("IPF", ipf_samples), ("control", ctrl_samples), ("CHP", meta.index[meta.diagnosis == "chp"])]:
        for g in markers + ["TNIK"]:
            if g == "TNIK":
                continue
            rho_g, p_g = stats.spearmanr(logc.loc["TNIK", samples].astype(float), logc.loc[g, samples].astype(float))
            corr_rows.append({"cohort": cohort, "gene": g, "spearman_r": float(rho_g), "p": float(p_g), "n": int(len(samples))})
    corr_df = pd.DataFrame(corr_rows)
    corr_df["fdr"] = corr_df.groupby("cohort")["p"].transform(lambda s: bh(s.values))
    corr_df.to_csv(OUT / "gse150910_tnik_marker_correlations.csv", index=False)

    # Does TNIK track the score in controls? 
    # build PC on controls using loadings from IPF so the score is comparable
    loadings = Vt[0]  # genes
    Zc = logc.loc[markers, ctrl_samples].T
    Zc = (Zc - M.mean()) / M.std(ddof=1)  # scale by IPF marker stats so score is in IPF units
    pc_ctrl = Zc.values @ loadings
    rho_c, p_c = stats.spearmanr(logc.loc["TNIK", ctrl_samples].astype(float), pc_ctrl)

    sev = {
        "ipf_n": int(len(ipf_samples)),
        "markers": markers,
        "pc1_variance_fraction": float(S[0] ** 2 / np.sum(S ** 2)),
        "pc1_loadings": {m: float(loadings[i]) for i, m in enumerate(markers)},
        "spearman_TNIK_vs_fibrosisPC1_within_IPF": {"r": float(rho), "p": float(p)},
        "spearman_residualized_age_sex_smoke": {"r": float(rho_p), "p": float(p_p), "n": int(ok.sum())},
        "pearson_residualized": {"r": float(pr), "p": float(pp)},
        "spearman_TNIK_vs_same_score_within_control": {"r": float(rho_c), "p": float(p_c), "n": int(len(ctrl_samples))},
    }
    print(json.dumps(sev, indent=2))
    (OUT / "gse150910_severity.json").write_text(json.dumps(sev, indent=2))

    # sample-level table for TNIK
    keep_genes = ["TNIK"] + markers
    tab = logc.loc[keep_genes].T
    tab["fibrosis_pc1"] = np.nan
    tab.loc[ipf_samples, "fibrosis_pc1"] = pc1
    tab.loc[ctrl_samples, "fibrosis_pc1_controlscale"] = pc_ctrl
    tab = tab.join(meta[["diagnosis", "Sex", "age", "ever_smoked", "rs35705950_genotype", "batch", "sample type"]])
    tab.to_csv(OUT / "gse150910_sample_logcpm.csv")

    summary = {
        "n_genes": int(counts.shape[0]),
        "n_samples": int(counts.shape[1]),
        "diagnosis_counts": meta["diagnosis"].value_counts().to_dict(),
        "tnik_mean_count": {
            "ipf": float(counts.loc["TNIK", ipf_samples].mean()),
            "control": float(counts.loc["TNIK", ctrl_samples].mean()),
            "chp": float(counts.loc["TNIK", meta.index[meta.diagnosis == "chp"]].mean()),
        },
        "tnik_detected_frac_count_ge_10": {
            "ipf": float((counts.loc["TNIK", ipf_samples] >= 10).mean()),
            "control": float((counts.loc["TNIK", ctrl_samples] >= 10).mean()),
        },
        "genomewide_rank_by_p": rank,
        "genomewide_n": int(len(gw)),
        "genomewide_n_fdr05": int(len(sig)),
        "tnik_fdr": float(tnik["mw_fdr"]),
        "tnik_hedges_g": float(tnik["hedges_g_ipf_minus_ctrl"]),
        "rank_by_abs_g": rank_g,
        "severity": sev,
    }
    return summary, focused


def analyze_32537():
    # parse series matrix metadata and expression
    meta_lines = {}
    expr_header = None
    # stream expression of only TNIK probe and a few marker probes
    # First get probe ids for markers from annot
    wanted_symbols = {"TNIK", "COL1A1", "COL1A2", "COL3A1", "ACTA2", "FN1", "POSTN", "MMP7", "CTHRC1", "SPP1", "GAPDH", "ACTB", "MUC5B", "SERPINE1"}
    probe_of = {}
    with gzip.open(RAW / "GPL6244.annot.gz", "rt", errors="replace") as f:
        header = None
        for line in f:
            if line.startswith("ID\t"):
                header = line.rstrip("\n").split("\t")
                sym_i = header.index("Gene symbol")
                continue
            if header is None or line.startswith("!") or line.startswith("#") or line.startswith("^"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= sym_i:
                continue
            sym = parts[sym_i]
            if sym in wanted_symbols and sym not in probe_of:
                probe_of[sym] = parts[0]
    print("probes", probe_of)
    wanted_probes = set(probe_of.values())
    # parse matrix
    char_rows = []
    titles = None
    expr = {}
    with gzip.open(RAW / "GSE32537_series_matrix.txt.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")[1:]]
                char_rows.append(vals)
            elif line.startswith("!series_matrix_table_begin"):
                header = f.readline().rstrip("\n").split("\t")
                # "ID_REF" sample ids
                sample_ids = [h.strip().strip('"') for h in header[1:]]
                for line in f:
                    if line.startswith("!series_matrix_table_end"):
                        break
                    parts = line.rstrip("\n").split("\t")
                    pid = parts[0].strip().strip('"')
                    if pid in wanted_probes:
                        expr[pid] = [float(x) if x not in ("", "null", "NA") else np.nan for x in parts[1:]]
                break
    # build meta
    meta = {"title": titles}
    for vals in char_rows:
        key = vals[0].split(":", 1)[0].strip()
        parsed = []
        for v in vals:
            if ":" in v:
                parsed.append(v.split(":", 1)[1].strip())
            else:
                parsed.append(v.strip())
        meta[key] = parsed
    m = pd.DataFrame(meta)
    m.index = sample_ids if len(sample_ids) == len(m) else m.index
    # series matrix sample order is GSM in table, titles align to same order
    print("n samples", len(sample_ids), "meta", m.shape)
    print(m["final diagnosis"].value_counts().to_dict())
    # expression frame probes x samples
    E = pd.DataFrame(expr, index=sample_ids).T
    E.index = [k for k in E.index]
    inv = {v: k for k, v in probe_of.items()}
    E.index = [inv[i] for i in E.index]
    # Affymetrix Gene ST matrix values are typically log2 already. Check range.
    print("TNIK value range", float(E.loc["TNIK"].min()), float(E.loc["TNIK"].max()), "median", float(E.loc["TNIK"].median()))
    m["fvc"] = pd.to_numeric(m["fvc pre-bronchodilator % predicted"], errors="coerce")
    m["dlco"] = pd.to_numeric(m["dlco % predicted"], errors="coerce")
    m["age_num"] = pd.to_numeric(m["age"], errors="coerce")
    m["sex_m"] = (m["gender"].str.lower() == "male").astype(float)
    # diagnosis groups
    # final diagnosis values
    print(m["final diagnosis"].unique()[:30])
    ipf_labels = {"IPF/UIP", "IPF", "UIP"}
    # inspect
    def is_ipf(x):
        x = str(x).upper()
        return ("IPF" in x) or x.strip() == "UIP"
    def is_ctrl(x):
        x = str(x).lower()
        return "control" in x or "normal" in x or "donor" in x or "unaffected" in x
    m["group"] = np.where(m["final diagnosis"].map(is_ipf), "IPF",
                    np.where(m["final diagnosis"].map(is_ctrl), "control", "other"))
    print(m["group"].value_counts().to_dict())
    # If IPF label rule is too broad, print diagnosis by group
    print(m.groupby(["group", "final diagnosis"]).size())

    rows = []
    for g in E.index:
        a = E.loc[g, m.index[m.group == "IPF"]].astype(float)
        b = E.loc[g, m.index[m.group == "control"]].astype(float)
        p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
        rows.append({
            "gene": g,
            "n_ipf": int(a.notna().sum()),
            "n_ctrl": int(b.notna().sum()),
            "median_ipf": float(a.median()),
            "median_ctrl": float(b.median()),
            "mean_ipf": float(a.mean()),
            "mean_ctrl": float(b.mean()),
            "delta_log2": float(a.mean() - b.mean()),
            "hedges_g": hedges_g(a.dropna().values, b.dropna().values),
            "cliffs_delta": cliffs_delta(a.dropna().values, b.dropna().values),
            "mw_p": float(p),
        })
    cmp = pd.DataFrame(rows)
    # OLS adjusted age sex for TNIK and markers, IPF vs control only
    sub = m[m.group.isin(["IPF", "control"])].copy()
    sub["ipf"] = (sub.group == "IPF").astype(float)
    X = sm.add_constant(sub[["ipf", "age_num", "sex_m"]].astype(float))
    ok = X.notna().all(axis=1)
    Xo = X.loc[ok]
    adj = []
    for g in E.index:
        y = E.loc[g, Xo.index].astype(float)
        fit = sm.OLS(y.values, Xo.values).fit()
        i = list(Xo.columns).index("ipf")
        adj.append({"gene": g, "ols_coef": float(fit.params[i]), "ols_p": float(fit.pvalues[i]), "n": int(fit.nobs)})
    adj = pd.DataFrame(adj)
    cmp = cmp.merge(adj, on="gene")
    cmp.to_csv(OUT / "gse32537_group_tests.csv", index=False)
    print(cmp)

    # severity within IPF: FVC, DLCO
    ipf = m[m.group == "IPF"].copy()
    sev_rows = []
    for outcome in ["fvc", "dlco"]:
        for g in E.index:
            y = E.loc[g, ipf.index].astype(float)
            x = ipf[outcome]
            mask = y.notna() & x.notna()
            if mask.sum() < 20:
                continue
            rho, p = stats.spearmanr(y[mask], x[mask])
            # adjusted OLS: expression ~ outcome + age + sex
            dd = pd.DataFrame({
                "y": y[mask].values,
                "x": x[mask].values,
                "age": ipf.loc[mask.index[mask] if False else y[mask].index, "age_num"].values,
                "sex": ipf.loc[y[mask].index, "sex_m"].values,
            })
            dd = dd.dropna()
            X = sm.add_constant(dd[["x", "age", "sex"]])
            fit = sm.OLS(dd["y"].values, X.values).fit()
            sev_rows.append({
                "gene": g,
                "outcome": outcome,
                "n": int(len(dd)),
                "spearman_r": float(rho),
                "spearman_p": float(p),
                "ols_coef_per_unit": float(fit.params[1]),
                "ols_p": float(fit.pvalues[1]),
                "direction_note": "negative coef means higher expression with lower lung function",
            })
    sev = pd.DataFrame(sev_rows)
    sev.to_csv(OUT / "gse32537_severity.csv", index=False)
    print(sev[sev.gene == "TNIK"])

    # also among non-IPF, is TNIK related to FVC? specificity
    oth = m[m.group != "IPF"].copy()
    spec = []
    for outcome in ["fvc", "dlco"]:
        y = E.loc["TNIK", oth.index].astype(float)
        x = oth[outcome]
        mask = y.notna() & x.notna()
        if mask.sum() >= 15:
            rho, p = stats.spearmanr(y[mask], x[mask])
            spec.append({"cohort": "nonIPF", "outcome": outcome, "n": int(mask.sum()), "spearman_r": float(rho), "p": float(p)})
    print("specificity", spec)
    (OUT / "gse32537_summary_extra.json").write_text(json.dumps({
        "probe_map": probe_of,
        "group_counts": m["group"].value_counts().to_dict(),
        "diagnoses": m["final diagnosis"].value_counts().to_dict(),
        "nonIPF_correlations": spec,
        "value_range_TNIK": [float(E.loc["TNIK"].min()), float(E.loc["TNIK"].max())],
        "assumption": "GPL6244 series matrix values are array intensities as deposited (HuGene-1_0-st matrices are log2-scale RMA-like; delta is treated as a log2 difference).",
    }, indent=2))
    # save sample level
    samp = m[["title", "final diagnosis", "group", "age", "gender", "fvc", "dlco", "smoking status"]].copy()
    for g in E.index:
        samp[g] = E.loc[g].values
    samp.to_csv(OUT / "gse32537_sample_level.csv")
    return cmp, sev


def analyze_242408():
    counts = pd.read_csv(RAW / "GSE242408_counts.txt.gz", sep="\t", index_col=0)
    print("242408", counts.shape, counts.columns.tolist())
    # gene ids are ENSG. Need symbols. Use a local mapping from GSE313078 TPM which has both, or from the counts? 
    # GSE313078 has gene_id and gene_name. Build map. TNIK ENSG00000154310 typically.
    tpm = pd.read_csv(RAW / "GSE313078_TPMs_all_samples.tsv.gz", sep="\t", usecols=["gene_id", "gene_name"])
    # gene_id may have version
    tpm["gene_id_nov"] = tpm["gene_id"].str.split(".").str[0]
    mp = dict(zip(tpm["gene_id_nov"], tpm["gene_name"]))
    # also versioned
    symbols = counts.index.map(lambda x: mp.get(str(x).split(".")[0], None))
    counts = counts.copy()
    counts["symbol"] = symbols
    print("mapped", counts["symbol"].notna().mean(), "TNIK rows", int((counts["symbol"] == "TNIK").sum()))
    # if TNIK missing, try to find by downloading? 
    if (counts["symbol"] == "TNIK").sum() == 0:
        # fallback: query mygene or ensembl
        import urllib.request
        url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens/TNIK?content-type=application/json"
        with urllib.request.urlopen(url, timeout=60) as r:
            d = json.load(r)
        print("ensembl TNIK", d.get("id"), d.get("display_name"))
        tnik_id = d["id"]
    else:
        tnik_id = counts.index[counts["symbol"] == "TNIK"][0]
        print("tnik id from map", tnik_id)

    # aggregate duplicate symbols by sum later for markers
    scr_ctrl = ["IPF108 Scr control", "IPF114 Scr control", "IPF119 Scr control"]
    scr_tgf = ["IPF108 Scr TGFbeta", "IPF114 Scr TGFbeta", "IPF119 Scr TGFbeta"]
    # confirm columns exist - earlier file had 'IPF108 Scr control' and 'IPF108 Scr TGFbeta' (no hyphen in file header seen as TGFbeta)
    print([c for c in counts.columns if "Scr" in c])

    def collapse(symbol):
        sub = counts.loc[counts["symbol"] == symbol, scr_ctrl + scr_tgf]
        if sub.empty:
            return None
        return sub.sum(axis=0)

    genes = ["TNIK", "COL1A1", "COL1A2", "COL3A1", "ACTA2", "FN1", "POSTN", "CTHRC1", "SERPINE1", "TGFB1", "GAPDH", "ACTB", "B2M"]
    # library size from all genes (numeric columns)
    num_cols = [c for c in counts.columns if c != "symbol"]
    lib = counts[num_cols].sum(axis=0)
    rows = []
    # paired by donor
    donors = ["IPF108", "IPF114", "IPF119"]
    for g in genes:
        vec = collapse(g)
        if vec is None:
            rows.append({"gene": g, "present": False})
            continue
        # logcpm using full library
        logv = np.log2((vec + 0.5) / (lib[vec.index] + 0.5) * 1e6)
        ctrl = np.array([logv[f"{d} Scr control"] for d in donors], float)
        tgf = np.array([logv[f"{d} Scr TGFbeta"] for d in donors], float)
        # counts too
        c_ctrl = np.array([vec[f"{d} Scr control"] for d in donors], float)
        c_tgf = np.array([vec[f"{d} Scr TGFbeta"] for d in donors], float)
        # paired t test on logcpm
        tstat, p = stats.ttest_rel(tgf, ctrl)
        # wilcoxon may fail n=3 if all same sign is ok actually scipy needs n>=1 differences nonzero
        try:
            w, pw = stats.wilcoxon(tgf - ctrl)
        except Exception as e:
            w, pw = np.nan, np.nan
        rows.append({
            "gene": g,
            "present": True,
            "counts_ctrl": c_ctrl.tolist(),
            "counts_tgf": c_tgf.tolist(),
            "logcpm_ctrl": ctrl.tolist(),
            "logcpm_tgf": tgf.tolist(),
            "mean_log2fc": float((tgf - ctrl).mean()),
            "paired_deltas": (tgf - ctrl).tolist(),
            "all_donors_same_direction": bool(np.all((tgf - ctrl) > 0) or np.all((tgf - ctrl) < 0)),
            "paired_t": float(tstat),
            "paired_t_p": float(p),
            "wilcoxon_p": float(pw) if pw == pw else None,
        })
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "gse242408_tgfb_scrambled.csv", index=False)
    print(df[["gene", "mean_log2fc", "paired_t_p", "all_donors_same_direction"]])
    return df


def main():
    print("=== GSE150910 ===")
    counts, meta = load_gse150910()
    summary, focused = analyze_150910(counts, meta)
    (OUT / "gse150910_summary.json").write_text(json.dumps(summary, indent=2))
    print("=== GSE32537 ===")
    analyze_32537()
    print("=== GSE242408 ===")
    analyze_242408()
    print("DONE")


if __name__ == "__main__":
    main()
