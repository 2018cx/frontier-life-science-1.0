#!/usr/bin/env python3
"""Memory-light donor-aware CTSS analysis on GSE169454 filtered 10x matrices."""
import gzip
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse, stats

ROOT = Path("/app/analysis/data/gse169/filtered")
OUT = Path("/app/analysis/out")
OUT.mkdir(exist_ok=True)

SAMPLES = [
    ("GSM5203389", "normal1", "normal", "normal1"),
    ("GSM5203390", "normal2", "normal", "normal2"),
    ("GSM5203391", "normal3", "normal", "normal3"),
    ("GSM5203392", "oa1", "OA", "OA1"),
    ("GSM5203393", "oa2", "OA", "OA2"),
    ("GSM5203394", "oa3", "OA", "OA3"),
    ("GSM5203395", "oa4", "OA", "OA4"),
]

PANELS = {
    "chondrocyte": ["COL2A1", "ACAN", "SOX9", "COMP", "COL9A1", "COL11A1", "FMOD"],
    "superficial": ["PRG4", "CLU", "FN1"],
    "hypertrophic": ["COL10A1", "IBSP", "MMP13", "RUNX2", "ALPL"],
    "fibro": ["COL1A1", "COL1A2", "COL3A1", "ASPN", "POSTN", "MMP2"],
    "catabolic": ["MMP13", "ADAMTS5", "ADAMTS4", "MMP1", "MMP3", "TNFAIP6"],
    "immune": ["PTPRC", "CD14", "LYZ", "CD68", "HLA-DRA", "FCGR3A", "LST1"],
    "prolif": ["MKI67", "TOP2A", "CDK1"],
}
FOCUS = sorted(set(sum(PANELS.values(), [])) | {
    "CTSS", "CTSK", "CTSL", "CTSB", "CTSC", "CTSD", "CTSH",
    "TIMP1", "TIMP3", "IL6", "CXCL8", "SPP1", "CHI3L1", "SERPINA1",
})


def read_genes(path):
    genes = []
    with gzip.open(path, "rt") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            genes.append(parts[1] if len(parts) > 1 else parts[0])
    return genes


def read_selected_rows(path, wanted_idx):
    """Return CSR of selected genes x cells, plus total UMI and detected genes per cell.
    wanted_idx: dict gene_row -> position in output.
    """
    with gzip.open(path, "rt") as f:
        line = f.readline()
        while line.startswith("%"):
            line = f.readline()
        n_genes, n_cells, n_entries = map(int, line.split())
        rows, cols, data = [], [], []
        lib = np.zeros(n_cells, dtype=np.float64)
        n_det = np.zeros(n_cells, dtype=np.int32)
        wanted = wanted_idx
        for line in f:
            r_s, c_s, v_s = line.split()
            r = int(r_s) - 1
            c = int(c_s) - 1
            v = float(v_s)
            lib[c] += v
            n_det[c] += 1
            out_r = wanted.get(r)
            if out_r is not None and v != 0:
                rows.append(out_r)
                cols.append(c)
                data.append(v)
    sub = sparse.coo_matrix((data, (rows, cols)), shape=(len(wanted), n_cells), dtype=np.float32).tocsr()
    return sub, lib, n_det, n_genes, n_cells, n_entries


def main():
    genes0 = read_genes(ROOT / "GSM5203389_normal1_filtered_features.tsv.gz")
    gene_to_row = {}
    for i, g in enumerate(genes0):
        gene_to_row.setdefault(g, i)
    keep = [g for g in FOCUS if g in gene_to_row]
    missing = [g for g in FOCUS if g not in gene_to_row]
    print("n_focus", len(keep), "missing", missing, flush=True)
    row_to_out = {gene_to_row[g]: i for i, g in enumerate(keep)}

    donor_rows = []
    frac_rows = []
    pb_rows = []
    # also collect per-cell CTSS and scores for a compact sample of correlations already summarized per donor

    for gsm, tag, group, donor in SAMPLES:
        feat = ROOT / f"{gsm}_{tag}_filtered_features.tsv.gz"
        genes = read_genes(feat)
        if genes != genes0:
            raise SystemExit("gene order mismatch " + donor)
        mtx = ROOT / f"{gsm}_{tag}_filtered_matrix.mtx.gz"
        print("reading", donor, flush=True)
        sub, lib, n_det, n_genes, n_cells, n_entries = read_selected_rows(mtx, row_to_out)
        print(donor, "cells", n_cells, "entries", n_entries, "subnnz", sub.nnz, flush=True)
        keep_cell = (lib >= 500) & (n_det >= 200) & (lib <= 60000)
        # dense only the small gene set
        counts = sub.toarray()  # genes x cells
        scale = np.maximum(lib, 1.0)
        norm = np.log1p(counts / scale * 1e4)
        scores = {}
        for name, panel in PANELS.items():
            gi = [keep.index(g) for g in panel if g in row_to_out.values() or g in keep]
            gi = [keep.index(g) for g in panel if g in keep]
            scores[name] = norm[gi].mean(axis=0)
        chondro_like = np.maximum.reduce([
            scores["chondrocyte"], scores["superficial"], scores["hypertrophic"], scores["fibro"]
        ])
        immune = scores["immune"]
        label = np.full(n_cells, "other", dtype=object)
        label[(chondro_like >= 0.15) & (chondro_like > immune + 0.05)] = "cartilage_lineage"
        label[(immune >= 0.25) & (immune >= chondro_like)] = "immune"
        state = np.full(n_cells, "non_cartilage", dtype=object)
        cart = label == "cartilage_lineage"
        state_names = np.array(["homeostatic_chondrocyte", "superficial", "hypertrophic_catabolic", "fibrocartilage"])
        state_mat = np.vstack([
            scores["chondrocyte"], scores["superficial"], scores["hypertrophic"], scores["fibro"]
        ])
        if cart.any():
            state[cart] = state_names[np.argmax(state_mat[:, cart], axis=0)]
        ctss = keep.index("CTSS")
        ctss_c = counts[ctss]
        ctss_l = norm[ctss]

        def add(mask_name, mask):
            if mask.sum() == 0:
                return
            donor_rows.append({
                "donor": donor,
                "group": group,
                "subset": mask_name,
                "n_cells": int(mask.sum()),
                "pct_ctss": float((ctss_c[mask] > 0).mean()),
                "mean_log_ctss": float(ctss_l[mask].mean()),
                "mean_count_ctss": float(ctss_c[mask].mean()),
                "sum_ctss": float(ctss_c[mask].sum()),
                "sum_umi": float(lib[mask].sum()),
                "mean_lib": float(lib[mask].mean()),
                "mean_ndet": float(n_det[mask].mean()),
                "mean_chondro": float(scores["chondrocyte"][mask].mean()),
                "mean_hyper": float(scores["hypertrophic"][mask].mean()),
                "mean_fibro": float(scores["fibro"][mask].mean()),
                "mean_catabolic": float(scores["catabolic"][mask].mean()),
                "mean_immune": float(scores["immune"][mask].mean()),
                "cpm_ctss": float(ctss_c[mask].sum() / lib[mask].sum() * 1e6),
            })

        add("all_qc", keep_cell)
        add("cartilage_lineage", keep_cell & cart)
        add("immune", keep_cell & (label == "immune"))
        add("other", keep_cell & (label == "other"))
        for st in state_names:
            add(st, keep_cell & (state == st))

        comp = pd.Series(state[keep_cell]).value_counts()
        nqc = int(keep_cell.sum())
        for st, n in comp.items():
            frac_rows.append({"donor": donor, "group": group, "state": st, "n": int(n), "fraction_of_qc": float(n / nqc), "n_qc": nqc})
        # label composition
        comp2 = pd.Series(label[keep_cell]).value_counts()
        for st, n in comp2.items():
            frac_rows.append({"donor": donor, "group": group, "state": "label:" + st, "n": int(n), "fraction_of_qc": float(n / nqc), "n_qc": nqc})

        m = keep_cell & cart
        if m.sum() >= 50:
            rho, p = stats.spearmanr(ctss_l[m], scores["catabolic"][m])
            rho2, p2 = stats.spearmanr(ctss_l[m], scores["hypertrophic"][m])
            rho3, p3 = stats.spearmanr(ctss_l[m], scores["fibro"][m])
            rho4, p4 = stats.spearmanr(ctss_l[m], scores["chondrocyte"][m])
            # also among CTSS-positive only? detection association: logistic-like rank of pct by state already covered
            donor_rows.append({
                "donor": donor, "group": group, "subset": "within_cartilage_spearman",
                "n_cells": int(m.sum()),
                "rho_catabolic": float(rho), "p_catabolic": float(p),
                "rho_hyper": float(rho2), "p_hyper": float(p2),
                "rho_fibro": float(rho3), "p_fibro": float(p3),
                "rho_chondro": float(rho4), "p_chondro": float(p4),
                "pct_ctss": float((ctss_c[m] > 0).mean()),
            })

        # pseudobulk CPM for every focus gene in cartilage and all QC
        for kind, mask in [("all_qc", keep_cell), ("cartilage", keep_cell & cart)]:
            if mask.sum() < 20:
                continue
            total = lib[mask].sum()
            summed = counts[:, mask].sum(axis=1)
            for g, raw in zip(keep, summed):
                cpm = raw / total * 1e6
                pb_rows.append({
                    "donor": donor, "group": group, "subset": kind, "gene": g,
                    "counts": float(raw), "cpm": float(cpm), "log2cpm1": float(np.log2(cpm + 1)),
                    "n_cells": int(mask.sum()), "total_umi": float(total),
                })
        print(donor, "qc", int(keep_cell.sum()), "cart", int((keep_cell & cart).sum()),
              "immune", int((keep_cell & (label == "immune")).sum()),
              "pct_ctss_cart", float((ctss_c[keep_cell & cart] > 0).mean()) if (keep_cell & cart).any() else None,
              flush=True)
        del sub, counts, norm

    donor_df = pd.DataFrame(donor_rows)
    donor_df.to_csv(OUT / "gse169454_donor_ctss.csv", index=False)
    pd.DataFrame(frac_rows).to_csv(OUT / "gse169454_state_fractions.csv", index=False)
    pbdf = pd.DataFrame(pb_rows)
    pbdf.to_csv(OUT / "gse169454_pseudobulk_focus.csv", index=False)

    def donor_test(subset, value):
        d = donor_df[(donor_df.subset == subset)].copy()
        if value not in d.columns or d.empty:
            print("skip", subset, value)
            return
        d = d[d[value].notna()]
        a = d.loc[d.group == "OA", value].astype(float)
        b = d.loc[d.group == "normal", value].astype(float)
        if len(a) >= 2 and len(b) >= 2:
            t, p = stats.ttest_ind(a, b, equal_var=False)
            try:
                u, pu = stats.mannwhitneyu(a, b, alternative="two-sided")
            except Exception:
                u, pu = np.nan, np.nan
            print(f"TEST {subset} {value}: OA n={len(a)} mean={a.mean():.4g} med={a.median():.4g} | N n={len(b)} mean={b.mean():.4g} med={b.median():.4g} | welch_p={p:.4g} mw_p={pu:.4g}")
        cols = [c for c in ["donor", "group", "n_cells", value] if c in d.columns]
        print(d[cols].to_string(index=False))

    print("\n===== DONOR SUMMARIES =====")
    for subset in ["all_qc", "cartilage_lineage", "immune", "other", "homeostatic_chondrocyte", "superficial", "hypertrophic_catabolic", "fibrocartilage"]:
        print("\n--", subset)
        donor_test(subset, "pct_ctss")
        donor_test(subset, "mean_log_ctss")
        donor_test(subset, "cpm_ctss")

    print("\n===== PSEUDOBULK cartilage CTSS and markers =====")
    sub = pbdf[pbdf.subset == "cartilage"]
    for g in ["CTSS", "MMP13", "ADAMTS5", "COL2A1", "ACAN", "SOX9", "COL1A1", "COL10A1", "PTPRC", "CTSK"]:
        s = sub[sub.gene == g]
        if s.empty:
            continue
        a = s.loc[s.group == "OA", "log2cpm1"]
        b = s.loc[s.group == "normal", "log2cpm1"]
        if len(a) >= 2 and len(b) >= 2:
            t, p = stats.ttest_ind(a, b, equal_var=False)
            print(f"{g:10} OA {a.mean():.3f} N {b.mean():.3f} dlog2 {a.mean()-b.mean():.3f} welch_p {p:.4g}")
        print(s[["donor", "group", "n_cells", "log2cpm1", "cpm"]].to_string(index=False))

    print("\n===== PAIRED STATE mean_log_ctss =====")
    states = ["homeostatic_chondrocyte", "superficial", "hypertrophic_catabolic", "fibrocartilage", "immune"]
    wide = donor_df[donor_df.subset.isin(states)]
    piv = wide.pivot_table(index=["donor", "group"], columns="subset", values="mean_log_ctss")
    print(piv.to_string())
    piv.to_csv(OUT / "gse169454_state_meanlog_ctss.csv")
    piv_p = wide.pivot_table(index=["donor", "group"], columns="subset", values="pct_ctss")
    print("\npct")
    print(piv_p.to_string())
    piv_p.to_csv(OUT / "gse169454_state_pct_ctss.csv")
    if "homeostatic_chondrocyte" in piv.columns:
        for col in ["hypertrophic_catabolic", "fibrocartilage", "superficial", "immune"]:
            if col not in piv.columns:
                continue
            both = piv[[col, "homeostatic_chondrocyte"]].dropna()
            if len(both) >= 3:
                diff = both[col] - both["homeostatic_chondrocyte"]
                t, p = stats.ttest_rel(both[col], both["homeostatic_chondrocyte"])
                print(f"paired log {col}-homeo n={len(both)} mean_diff={diff.mean():.4f} t={t:.3f} p={p:.4g}")
            if col in piv_p.columns:
                both = piv_p[[col, "homeostatic_chondrocyte"]].dropna()
                if len(both) >= 3:
                    diff = both[col] - both["homeostatic_chondrocyte"]
                    t, p = stats.ttest_rel(both[col], both["homeostatic_chondrocyte"])
                    print(f"paired pct {col}-homeo n={len(both)} mean_diff={diff.mean():.4f} t={t:.3f} p={p:.4g}")

    print("\n===== WITHIN DONOR SPEARMAN =====")
    sp = donor_df[donor_df.subset == "within_cartilage_spearman"]
    cols = [c for c in sp.columns if c.startswith("rho") or c.startswith("p_") or c in ("donor", "group", "n_cells", "pct_ctss")]
    print(sp[cols].to_string(index=False))
    if len(sp):
        print("mean rho_catabolic", sp.rho_catabolic.mean(), "mean rho_hyper", sp.rho_hyper.mean(), "mean rho_fibro", sp.rho_fibro.mean(), "mean rho_chondro", sp.rho_chondro.mean())

    print("\n===== STATE FRACTIONS =====")
    fr = pd.DataFrame(frac_rows)
    print(fr.pivot_table(index=["donor", "group"], columns="state", values="fraction_of_qc").to_string())

if __name__ == "__main__":
    main()
