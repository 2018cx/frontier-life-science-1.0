#!/usr/bin/env python3
"""Relative marker-state analysis for CTSS in GSE169454.

States are assigned from within-sample percentiles of marker-panel scores,
not from absolute cutoffs. CTSS is excluded from every panel.
"""
import gzip
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse, stats

ROOT = Path("/app/analysis/data/gse169/filtered")
OUT = Path("/app/analysis/out")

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
    "chondrocyte": ["COL2A1", "ACAN", "SOX9", "COMP", "COL9A1", "COL11A1"],
    "prg4": ["PRG4"],
    "hypertrophic": ["COL10A1", "IBSP", "MMP13", "RUNX2"],
    "fibro": ["COL1A1", "COL1A2", "COL3A1", "ASPN", "POSTN"],
    "catabolic": ["MMP13", "ADAMTS5", "ADAMTS4", "MMP1", "MMP3", "TNFAIP6"],
    "immune": ["PTPRC", "LYZ", "CD68", "HLA-DRA", "FCGR3A", "LST1", "CD74"],
}
EXTRA = ["CTSS", "CTSK", "CTSL", "CTSB", "CTSC", "CD14", "SPP1", "CHI3L1"]
FOCUS = sorted(set(sum(PANELS.values(), [])) | set(EXTRA))


def read_genes(path):
    genes = []
    with gzip.open(path, "rt") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            genes.append(parts[1] if len(parts) > 1 else parts[0])
    return genes


def read_selected(path, row_to_out):
    with gzip.open(path, "rt") as f:
        line = f.readline()
        while line.startswith("%"):
            line = f.readline()
        n_genes, n_cells, n_entries = map(int, line.split())
        rows, cols, data = [], [], []
        lib = np.zeros(n_cells, dtype=np.float64)
        ndet = np.zeros(n_cells, dtype=np.int32)
        for line in f:
            r_s, c_s, v_s = line.split()
            r = int(r_s) - 1
            c = int(c_s) - 1
            v = float(v_s)
            lib[c] += v
            ndet[c] += 1
            out_r = row_to_out.get(r)
            if out_r is not None and v:
                rows.append(out_r)
                cols.append(c)
                data.append(v)
    sub = sparse.coo_matrix((data, (rows, cols)), shape=(len(set(row_to_out.values())), n_cells), dtype=np.float32).tocsr()
    # shape uses max index+? len(row_to_out) if unique
    return sub, lib, ndet


def pct_high(x, q=75):
    thr = np.percentile(x, q)
    # if many zeros, percentile may be 0; then use >0 and among positive top
    if thr <= 0:
        pos = x[x > 0]
        if len(pos) == 0:
            return np.zeros(len(x), dtype=bool), 0.0
        thr = np.percentile(pos, 50)
        return x >= thr, float(thr)
    return x >= thr, float(thr)


def main():
    genes0 = read_genes(ROOT / "GSM5203389_normal1_filtered_features.tsv.gz")
    g2r = {}
    for i, g in enumerate(genes0):
        g2r.setdefault(g, i)
    keep = [g for g in FOCUS if g in g2r]
    missing = [g for g in FOCUS if g not in g2r]
    print("missing", missing, "nkeep", len(keep), flush=True)
    row_to_out = {g2r[g]: i for i, g in enumerate(keep)}

    rows = []
    corr_rows = []
    state_ctss = []
    for gsm, tag, group, donor in SAMPLES:
        genes = read_genes(ROOT / f"{gsm}_{tag}_filtered_features.tsv.gz")
        if genes != genes0:
            raise SystemExit("mismatch")
        print("read", donor, flush=True)
        sub, lib, ndet = read_selected(ROOT / f"{gsm}_{tag}_filtered_matrix.mtx.gz", row_to_out)
        # fix shape if needed
        counts = np.zeros((len(keep), sub.shape[1]), dtype=np.float32)
        counts[: sub.shape[0]] = sub.toarray()
        qc = (lib >= 500) & (ndet >= 200) & (lib <= 60000)
        norm = np.log1p(counts / np.maximum(lib, 1) * 1e4)
        scores = {}
        for name, panel in PANELS.items():
            gi = [keep.index(g) for g in panel if g in keep]
            scores[name] = norm[gi].mean(axis=0)
        # relative high calls within QC cells, thresholds from QC distribution
        flags = {}
        for name, sc in scores.items():
            flag, thr = pct_high(sc[qc], 80)
            full = np.zeros(len(sc), dtype=bool)
            full[np.where(qc)[0][flag]] = True
            flags[name] = full
            print(donor, name, "thr", round(thr, 3), "frac_qc", round(full[qc].mean(), 3), flush=True)
        # priority state: immune > hypertrophic > fibro > catabolic_not_hyper > prg4_high homeostatic > other cartilage
        state = np.full(len(lib), "other", dtype=object)
        # cartilage-capable if any matrix program is nonzero-ish
        ecm = (scores["chondrocyte"] + scores["prg4"] + scores["fibro"] + scores["hypertrophic"]) > 0.05
        state[qc & ecm] = "low_marker_cartilage"
        state[qc & flags["prg4"] & ecm] = "prg4_high"
        state[qc & flags["catabolic"] & ~flags["hypertrophic"] & ~flags["fibro"]] = "catabolic_other"
        state[qc & flags["fibro"] & ~flags["immune"]] = "fibro_high"
        state[qc & flags["hypertrophic"]] = "hypertrophic_high"
        state[qc & flags["immune"]] = "immune_high"
        # homeostatic: high chondrocyte, not high catabolic/fibro/hyper/immune
        state[qc & flags["chondrocyte"] & ~flags["catabolic"] & ~flags["fibro"] & ~flags["hypertrophic"] & ~flags["immune"]] = "homeostatic_high"

        ctss_i = keep.index("CTSS")
        ctss_c = counts[ctss_i]
        ctss_l = norm[ctss_i]
        for st in ["homeostatic_high", "prg4_high", "catabolic_other", "hypertrophic_high", "fibro_high", "immune_high", "low_marker_cartilage", "other"]:
            m = qc & (state == st)
            if m.sum() < 5:
                continue
            state_ctss.append({
                "donor": donor, "group": group, "state": st, "n": int(m.sum()),
                "pct_ctss": float((ctss_c[m] > 0).mean()),
                "mean_log_ctss": float(ctss_l[m].mean()),
                "cpm_ctss": float(ctss_c[m].sum() / lib[m].sum() * 1e6),
                "mean_catabolic": float(scores["catabolic"][m].mean()),
                "mean_hyper": float(scores["hypertrophic"][m].mean()),
                "mean_fibro": float(scores["fibro"][m].mean()),
                "mean_immune": float(scores["immune"][m].mean()),
                "mean_chondro": float(scores["chondrocyte"][m].mean()),
                "frac_of_qc": float(m.sum() / qc.sum()),
            })
        # within QC cartilage-like (not immune_high): spearman CTSS vs scores
        m = qc & (state != "immune_high")
        if m.sum() > 100:
            for name in ["catabolic", "hypertrophic", "fibro", "chondrocyte", "prg4", "immune"]:
                rho, p = stats.spearmanr(ctss_l[m], scores[name][m])
                corr_rows.append({"donor": donor, "group": group, "n": int(m.sum()), "score": name, "rho": float(rho), "p": float(p), "pct_ctss": float((ctss_c[m] > 0).mean())})
        # detection enrichment: odds of CTSS>0 in catabolic/hyper/fibro/immune vs homeostatic
        def odds(mask_a, mask_b):
            a = ctss_c[mask_a] > 0
            b = ctss_c[mask_b] > 0
            # Haldane-Anscombe
            table = np.array([[a.sum() + 0.5, (~a).sum() + 0.5], [b.sum() + 0.5, (~b).sum() + 0.5]])
            oddsr = (table[0, 0] / table[0, 1]) / (table[1, 0] / table[1, 1])
            # fisher
            oddsr_f, p = stats.fisher_exact([[int(a.sum()), int((~a).sum())], [int(b.sum()), int((~b).sum())]])
            return int(mask_a.sum()), int(mask_b.sum()), float(a.mean()) if mask_a.any() else None, float(b.mean()) if mask_b.any() else None, float(oddsr_f), float(p)
        base = qc & (state == "homeostatic_high")
        if base.sum() >= 20:
            for st in ["catabolic_other", "hypertrophic_high", "fibro_high", "immune_high", "prg4_high"]:
                m = qc & (state == st)
                if m.sum() < 10:
                    continue
                n1, n0, p1, p0, orf, p = odds(m, base)
                rows.append({"donor": donor, "group": group, "contrast": f"{st}_vs_homeostatic", "n_state": n1, "n_base": n0, "pct_state": p1, "pct_base": p0, "OR": orf, "fisher_p": p})
        print(donor, "qc", int(qc.sum()), "pctCTSS", float((ctss_c[qc] > 0).mean()), flush=True)

    st = pd.DataFrame(state_ctss)
    st.to_csv(OUT / "gse169454_relative_state_ctss.csv", index=False)
    cor = pd.DataFrame(corr_rows)
    cor.to_csv(OUT / "gse169454_relative_corr.csv", index=False)
    enr = pd.DataFrame(rows)
    enr.to_csv(OUT / "gse169454_ctss_state_or.csv", index=False)
    print("\nSTATE TABLE")
    print(st.to_string(index=False))
    print("\nCORR")
    print(cor.to_string(index=False))
    print("\nOR")
    print(enr.to_string(index=False))
    # donor-mean of rho
    if len(cor):
        print("\nmean rho by score")
        print(cor.groupby("score")["rho"].agg(["mean", "median", "min", "max"]))
        print("OA vs normal mean rho")
        print(cor.groupby(["group", "score"])["rho"].mean())

if __name__ == "__main__":
    main()
