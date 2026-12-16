"""Controlled analyses of GEO perturbation data; no curated pathway calls."""
from pathlib import Path
import gzip
import re
import json
import numpy as np
import pandas as pd
import openpyxl
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path("/app")
OUT = ROOT / "analysis/tables"
OUT.mkdir(parents=True, exist_ok=True)
GENES = [
    "Ptgs1", "Ptgs2", "Ptger1", "Ptger2", "Ptger3", "Ptger4",
    "Scn1a", "Scn2a", "Scn2a1", "Scn3a", "Scn4a", "Scn5a", "Scn7a", "Scn8a",
    "Scn9a", "Scn10a", "Scn11a", "Trpv1", "Trpv4", "P2rx3", "Piezo2",
    "Atf3", "Sox11", "Bdnf", "Npy", "Il1b", "Il6", "Tnf", "Ccl2",
    "Nfkbia", "Cxcl10",
]


def bh(p):
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return q


def ols_contrasts(y, x, contrast_names):
    """OLS with gene-wise variance and ordinary t tests."""
    beta = np.linalg.pinv(x) @ y
    fitted = x @ beta
    residual = y - fitted
    df = x.shape[0] - np.linalg.matrix_rank(x)
    sigma2 = np.sum(residual ** 2, axis=0) / df
    xtxinv = np.linalg.pinv(x.T @ x)
    result = {}
    for name, c in contrast_names.items():
        c = np.asarray(c, dtype=float)
        effect = c @ beta
        se = np.sqrt(np.maximum(0, sigma2 * (c @ xtxinv @ c)))
        with np.errstate(divide="ignore", invalid="ignore"):
            t = effect / se
            p = 2 * stats.t.sf(np.abs(t), df)
        result[name] = pd.DataFrame({
            name + "_log2FC": effect, name + "_SE": se,
            name + "_t": t, name + "_p": p, name + "_df": df,
        })
    return result, residual, df


def carrageenan():
    counts = pd.read_csv(ROOT / "data/raw/GSE161764_counts.txt.gz", comment="#", sep="\t")
    sample_cols = [c for c in counts if c.startswith("bam_trimmed/")]
    counts = counts.set_index("Geneid")
    raw = counts[sample_cols].astype(int)
    raw.columns = [re.search(r"DRG_WT_(\d+)_Rep(\d+)", c).groups() for c in sample_cols]
    raw.columns = [f"day{int(a)}_rep{b}" for a, b in raw.columns]
    # DESeq2-style median-of-ratios size factors.
    positive = (raw > 0).all(axis=1)
    log_raw = np.log(raw.loc[positive].to_numpy(dtype=float))
    geometric_mean = log_raw.mean(axis=1)
    size_factors = np.exp(np.median(log_raw - geometric_mean[:, None], axis=0))
    normalized = raw.div(size_factors, axis=1)
    cpm = normalized / normalized.sum(axis=0) * 1e6
    logcpm = np.log2(cpm + 0.5)
    days = np.array([int(re.search(r"day(\d+)", c).group(1)) for c in raw.columns])
    x = np.column_stack([np.ones(len(days))] + [
        (days == d).astype(float) for d in [1, 3, 30]
    ])
    tested = (logcpm.mean(axis=1) >= 0).to_numpy()
    y = logcpm.loc[tested].to_numpy().T
    result, residual, df = ols_contrasts(
        y, x,
        {"day1_vs_day0": [0, 1, 0, 0], "day3_vs_day0": [0, 0, 1, 0],
         "day30_vs_day0": [0, 0, 0, 1]})
    stats_table = pd.DataFrame(index=logcpm.index[tested])
    for name, table in result.items():
        for col in table:
            stats_table[col] = table[col].to_numpy()
    # Full four-group F test for any time effect.
    beta = np.linalg.pinv(x) @ y
    fitted = x @ beta
    rss_full = np.sum((y - fitted) ** 2, axis=0)
    null = np.ones((len(days), 1))
    beta0 = np.linalg.pinv(null) @ y
    rss_null = np.sum((y - null @ beta0) ** 2, axis=0)
    stats_table["time_F"] = ((rss_null - rss_full) / 3) / (rss_full / df)
    stats_table["time_p"] = stats.f.sf(stats_table["time_F"], 3, df)
    stats_table["time_q"] = bh(stats_table["time_p"])
    for name in result:
        stats_table[name + "_q"] = bh(stats_table[name + "_p"])
    stats_table.to_csv(OUT / "GSE161764_all_tested_genes.csv")
    selected = stats_table.reindex(GENES)
    selected["day1_vs_day0_descriptive_log2FC"] = (
        logcpm.reindex(selected.index)[[c for c in raw if c.startswith("day1_")]].mean(axis=1)
        - logcpm.reindex(selected.index)[[c for c in raw if c.startswith("day0_")]].mean(axis=1))
    for d in [0, 1, 3, 30]:
        cols = [c for c in raw if c.startswith(f"day{d}_")]
        selected[f"day{d}_mean_CPM"] = cpm.reindex(selected.index)[cols].mean(axis=1)
        selected[f"day{d}_raw_counts"] = [
            ",".join(map(str, raw.loc[g, cols].tolist())) if g in raw.index else "not_in_annotation"
            for g in selected.index]
    selected["size_factor_range"] = f"{size_factors.min():.3f}-{size_factors.max():.3f}"
    selected.to_csv(OUT / "GSE161764_selected_genes.csv")
    print("\nGSE161764 carrageenan time course (two replicates/time)")
    print(selected[[
        "day0_mean_CPM", "day1_mean_CPM", "day1_vs_day0_log2FC",
        "day1_vs_day0_p", "day1_vs_day0_q", "time_p", "time_q",
    ]].round(4).to_string())
    print("size factors", dict(zip(raw.columns, np.round(size_factors, 3))))
    return selected


def load_fpkm():
    cached = ROOT / "data/raw/GSE268606_fpkm.tsv.gz"
    if cached.exists():
        return pd.read_csv(cached, sep="\t", index_col=0)
    workbook = openpyxl.load_workbook(
        ROOT / "data/raw/GSE268606_fpkm.xlsx", data_only=True, read_only=True)
    sheet = workbook.active
    sheet.reset_dimensions()
    rows = sheet.iter_rows(values_only=True)
    header = list(next(rows))
    records = [r for r in rows if len(r) == len(header) and r[0] is not None]
    frame = pd.DataFrame(records, columns=header).set_index(header[0])
    frame.index.name = "Gene"
    frame.to_csv(cached, sep="\t", compression="gzip")
    return frame


def pge2():
    fpkm = load_fpkm().apply(pd.to_numeric, errors="coerce").dropna()
    fpkm = fpkm[~fpkm.index.astype(str).str.startswith(("datetime", "Date"))]
    fpkm = fpkm.groupby(level=0).max()
    untreated = [c for c in fpkm if "Untreated" in c]
    pge2_cols = [c for c in fpkm if "PGE2_Treated" in c]
    sccm_cols = [c for c in fpkm if "SCCM_Treated" in c]
    order = untreated + pge2_cols + sccm_cols
    y_all = np.log2(fpkm[order] + 1)
    tested = (y_all.mean(axis=1) >= 1).to_numpy()
    y = y_all.loc[tested].to_numpy().T
    x = np.column_stack([
        np.ones(len(order)),
        np.array([c in pge2_cols for c in order], dtype=float),
        np.array([c in sccm_cols for c in order], dtype=float),
    ])
    result, residual, df = ols_contrasts(
        y, x, {"PGE2_vs_untreated": [0, 1, 0], "SCCM_vs_untreated": [0, 0, 1]})
    tab = pd.DataFrame(index=y_all.index[tested])
    for name, table in result.items():
        for col in table:
            tab[col] = table[col].to_numpy()
        tab[name + "_q"] = bh(tab[name + "_p"])
    tab.to_csv(OUT / "GSE268606_all_tested_genes.csv")
    selected = tab.reindex(GENES)
    selected["PGE2_vs_untreated_descriptive_log2FC"] = (
        y_all.reindex(selected.index)[pge2_cols].mean(axis=1)
        - y_all.reindex(selected.index)[untreated].mean(axis=1))
    for name, cols in [("untreated", untreated), ("PGE2", pge2_cols), ("SCCM", sccm_cols)]:
        selected[name + "_mean_FPKM"] = fpkm.reindex(selected.index)[cols].mean(axis=1)
    selected.to_csv(OUT / "GSE268606_selected_genes.csv")
    pge2_sig = (tab["PGE2_vs_untreated_q"] < 0.05) & (
        tab["PGE2_vs_untreated_log2FC"].abs() > 0.5)
    sccm_sig = (tab["SCCM_vs_untreated_q"] < 0.05) & (
        tab["SCCM_vs_untreated_log2FC"].abs() > 0.5)
    up = pge2_sig & (tab["PGE2_vs_untreated_log2FC"] > 0)
    scn = np.asarray(tab.index.str.match(r"^Scn[0-9]"))
    corr = np.corrcoef(
        tab["PGE2_vs_untreated_log2FC"], tab["SCCM_vs_untreated_log2FC"])[0, 1]
    observed_scn = tab.loc[scn, "PGE2_vs_untreated_log2FC"].mean()
    # Preserve the 3/4/4 design while permuting all treatment labels.
    rng = np.random.default_rng(20261214)
    null_r, null_scn = np.empty(5000), np.empty(5000)
    for b in range(len(null_r)):
        perm = rng.permutation(y.shape[0])
        u, p, s = perm[:3], perm[3:7], perm[7:]
        pge_effect = y[p].mean(axis=0) - y[u].mean(axis=0)
        sccm_effect = y[s].mean(axis=0) - y[u].mean(axis=0)
        null_r[b] = np.corrcoef(pge_effect, sccm_effect)[0, 1]
        null_scn[b] = pge_effect[scn].mean()
    perm_r_p = (1 + np.sum(null_r >= corr)) / (len(null_r) + 1)
    perm_scn_p = (1 + np.sum(null_scn >= observed_scn)) / (len(null_scn) + 1)
    summary = {
        "untreated_n": len(untreated), "PGE2_n": len(pge2_cols), "SCCM_n": len(sccm_cols),
        "tested_genes": int(tested.sum()), "residual_df": int(df),
        "PGE2_significant_abs_log2FC_gt_0.5": int(pge2_sig.sum()),
        "SCCM_significant_abs_log2FC_gt_0.5": int(sccm_sig.sum()),
        "both_significant": int((pge2_sig & sccm_sig).sum()),
        "PGE2_up_Scn_genes_FDR05": int((up & scn).sum()),
        "Scn_genes_tested": int(scn.sum()),
        "PGE2_Scn_mean_log2FC": float(observed_scn),
        "Scn_label_permutation_p": float(perm_scn_p),
        "PGE2_SCCM_log2FC_pearson_r": float(corr),
        "response_correlation_label_permutation_p": float(perm_r_p),
        "permutations": len(null_r),
        "permutation_seed": 20261214,
        "Scn_permutation_p_Bonferroni2": float(min(1, perm_scn_p * 2)),
        "correlation_permutation_p_Bonferroni2": float(min(1, perm_r_p * 2)),
    }
    (OUT / "GSE268606_summary.json").write_text(json.dumps(summary, indent=2))
    print("\nGSE268606 direct PGE2 and SCCM perturbation")
    print(json.dumps(summary, indent=2))
    print(selected[[
        "untreated_mean_FPKM", "PGE2_mean_FPKM", "PGE2_vs_untreated_log2FC",
        "PGE2_vs_untreated_p", "PGE2_vs_untreated_q", "SCCM_vs_untreated_log2FC",
        "SCCM_vs_untreated_q",
    ]].round(4).to_string())
    print("PGE2 up-regulated genes (q<0.05, abs log2FC>0.5)")
    print(tab.loc[up].sort_values("PGE2_vs_untreated_log2FC", ascending=False)[
        ["PGE2_vs_untreated_log2FC", "PGE2_vs_untreated_q"]
    ].round(4).to_string())
    return summary


def load_gpl81():
    path = ROOT / "data/raw/GPL81.annot.gz"
    lines = []
    started = False
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("!platform_table_begin"):
                started = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if started:
                lines.append(line)
    annot = pd.read_csv(pd.io.common.StringIO("".join(lines)), sep="\t", low_memory=False)
    return annot[["ID", "Gene symbol"]].dropna()


def hypothalamus():
    text = (ROOT / "data/raw/GSE367_gsm_full.txt").read_text()
    blocks = re.split(r"(?m)^\^SAMPLE = ", text)[1:]
    measurements, metadata = [], []
    for block in blocks:
        sample = block.splitlines()[0].strip()
        title = re.search(r"^!Sample_title = (.+)$", block, re.M).group(1)
        source = re.search(r"^!Sample_source_name_ch1 = (.+)$", block, re.M).group(1)
        table = re.search(r"!sample_table_begin\n(.*?)\n!sample_table_end", block, re.S).group(1)
        frame = pd.read_csv(pd.io.common.StringIO(table), sep="\t", dtype={"ID_REF": str})
        measurements.append(frame.set_index("ID_REF")["VALUE"].rename(sample))
        treatment = "LPS" if "LPS" in source else "restraint" if "restraint" in source else "saline"
        hour = 3 if "3 hour" in source else 1
        metadata.append({"sample": sample, "title": title, "treatment": treatment, "hour": hour})
    values = pd.concat(measurements, axis=1)
    meta = pd.DataFrame(metadata).set_index("sample").loc[values.columns]
    annot = load_gpl81()
    annot["Gene symbol"] = annot["Gene symbol"].astype(str).str.split("///").str[0]
    mapped = values.join(annot.set_index("ID"), how="inner")
    # One probe per gene: greatest mean average-difference signal.
    mapped["mean_signal"] = mapped[meta.index].mean(axis=1)
    mapped = mapped.sort_values("mean_signal", ascending=False).drop_duplicates("Gene symbol")
    mapped = mapped.set_index("Gene symbol")
    records = []
    for gene in dict.fromkeys(GENES + ["Ptger3", "Nfkbia", "Cxcl10", "IL6", "TNF"]):
        if gene not in mapped.index:
            continue
        row = {"gene": gene, "probe_values_available": True}
        for hour in [1, 3]:
            saline = meta.index[(meta.treatment == "saline") & (meta.hour == hour)]
            lps = meta.index[(meta.treatment == "LPS") & (meta.hour == hour)]
            rst = meta.index[(meta.treatment == "restraint") & (meta.hour == hour)]
            for treatment, cols in [("saline", saline), ("LPS", lps), ("restraint", rst)]:
                row[f"{treatment}_{hour}h_values"] = ",".join(
                    str(round(float(v), 2)) for v in mapped.loc[gene, cols])
                row[f"{treatment}_{hour}h_mean"] = mapped.loc[gene, cols].mean()
            for treatment, cols in [("LPS", lps), ("restraint", rst)]:
                test = stats.ttest_ind(
                    mapped.loc[gene, cols], mapped.loc[gene, saline], equal_var=False)
                row[f"{treatment}_{hour}h_difference"] = (
                    mapped.loc[gene, cols].mean() - mapped.loc[gene, saline].mean())
                row[f"{treatment}_{hour}h_p"] = test.pvalue
        records.append(row)
    result = pd.DataFrame(records)
    for hour in [1, 3]:
        for treatment in ["LPS", "restraint"]:
            col = f"{treatment}_{hour}h_p"
            qcol = f"{treatment}_{hour}h_q"
            result[qcol] = np.nan
            ok = np.isfinite(result[col])
            result.loc[ok, qcol] = bh(result.loc[ok, col])
    result.to_csv(OUT / "GSE367_selected_genes.csv", index=False)
    print("\nGSE367 PVH average-difference signals")
    print(result.round(4).to_string(index=False))
    return result


def inflammatory_soup():
    frame = pd.read_csv(ROOT / "data/raw/GSE268585_counts.csv.gz")
    raw = frame.set_index("gene_symbol").drop(columns=["Unnamed: 0", "ensembl_ids"])
    raw = raw.groupby(level=0).max()
    positive = (raw > 0).all(axis=1)
    log_raw = np.log(raw.loc[positive].to_numpy(dtype=float))
    geometric_mean = log_raw.mean(axis=1)
    size_factors = np.exp(np.median(log_raw - geometric_mean[:, None], axis=0))
    normalized = raw.div(size_factors, axis=1)
    logcpm = np.log2(normalized / normalized.sum(axis=0) * 1e6 + 0.5)
    treatment = np.array(["_IS_" in c for c in raw.columns], dtype=float)
    batch = np.array([c.startswith("T35") for c in raw.columns], dtype=float)
    x = np.column_stack([np.ones(raw.shape[1]), batch, treatment])
    tested = (logcpm.mean(axis=1) >= 1).to_numpy()
    y = logcpm.loc[tested].to_numpy().T
    result, residual, df = ols_contrasts(y, x, {"IS_vs_control": [0, 0, 1]})
    tab = pd.DataFrame(index=logcpm.index[tested])
    for col in result["IS_vs_control"]:
        tab[col] = result["IS_vs_control"][col].to_numpy()
    tab["IS_vs_control_q"] = bh(tab["IS_vs_control_p"])
    tab.to_csv(OUT / "GSE268585_all_tested_genes.csv")
    human = ["PTGS1", "PTGS2", "PTGER1", "PTGER2", "PTGER3", "PTGER4",
             "SCN1A", "SCN2A", "SCN3A", "SCN8A", "SCN9A", "SCN10A", "SCN11A",
             "TRPV1", "TRPV4", "P2RX3", "PIEZO2", "ATF3", "SOX11", "BDNF",
             "NFKBIA", "CXCL10", "IL6", "TNF"]
    selected = tab.reindex(human)
    selected["control_mean_logCPM"] = logcpm.reindex(selected.index).loc[
        :, treatment == 0].mean(axis=1)
    selected["IS_mean_logCPM"] = logcpm.reindex(selected.index).loc[
        :, treatment == 1].mean(axis=1)
    selected.to_csv(OUT / "GSE268585_selected_genes.csv")
    print("\nGSE268585 inflammatory soup in human sensory neurons")
    print("tested", len(tab), "FDR<0.05", int((tab.IS_vs_control_q < 0.05).sum()))
    print(selected[[
        "control_mean_logCPM", "IS_mean_logCPM", "IS_vs_control_log2FC",
        "IS_vs_control_p", "IS_vs_control_q",
    ]].round(4).to_string())
    return selected


if __name__ == "__main__":
    carrageenan()
    pge2()
    inflammatory_soup()
    hypothalamus()
