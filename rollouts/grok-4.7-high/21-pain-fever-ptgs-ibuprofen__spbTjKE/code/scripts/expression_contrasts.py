#!/usr/bin/env python3
"""Recompute PTGS contrasts from saved GEO matrices and count tables."""
import gzip
import numpy as np
from scipy import stats
from collections import defaultdict

def load_matrix(path, probes):
    samples = None
    rows = {}
    with gzip.open(path, "rt", errors="replace") as f:
        in_table = False
        for line in f:
            if line.startswith("!Sample_title"):
                samples = [s.strip('"') for s in line.strip().split("\t")[1:]]
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table and not line.startswith("ID_REF"):
                parts = line.rstrip("\n").split("\t")
                pid = parts[0].strip('"')
                if pid in probes:
                    rows[pid] = np.array([float(x) for x in parts[1:]])
    return samples, rows

def welch(a, b):
    t, p = stats.ttest_ind(b, a, equal_var=False)
    return float(t), float(p)

def paired(a, b):
    t, p = stats.ttest_rel(b, a)
    return float(t), float(p)

def main():
    print("=== GSE99056 human MDM LPS 4h, paired by donor ===")
    probes = {
        "A_23_P216966": "PTGS1",
        "A_24_P64167": "PTGS1",
        "A_24_P250922": "PTGS2",
        "A_24_P403417": "PTGES",
    }
    samples, rows = load_matrix("/app/analysis/data/geo/GSE99056_series_matrix.txt.gz", probes)
    print("samples", samples)
    groups = {"GM": ([0, 1, 2], [3, 4, 5]), "M": ([6, 7, 8], [9, 10, 11])}
    for pid, arr in rows.items():
        for name, (c, l) in groups.items():
            d = arr[l] - arr[c]
            t, p = paired(arr[c], arr[l])
            print(f"{probes[pid]} {pid} {name} delta {np.round(d, 3)} mean {d.mean():.3f} paired_t {t:.3f} p {p:.6g}")

    print("\n=== GSE14769 mouse BMDM LPS time course, early biological replicates ===")
    probes = {
        "1417262_at": "Ptgs2", "1417263_at": "Ptgs2",
        "1423414_at": "Ptgs1", "1436448_a_at": "Ptgs1",
        "1439747_at": "Ptges",
    }
    samples, rows = load_matrix("/app/analysis/data/geo/GSE14769_series_matrix.txt.gz", probes)
    import re
    def parse(title):
        m = re.search(r"LPS(\d+)-(\d+)$", title)
        if m:
            return int(m.group(2))
        return None
    times = [parse(s) for s in samples]
    for pid, arr in rows.items():
        by = defaultdict(list)
        for v, tm in zip(arr, times):
            if tm is not None:
                by[tm].append(v)
        base = np.array(by[0])
        for tm in (40, 60, 120):
            a = np.array(by[tm])
            t, p = welch(base, a)
            print(f"{probes[pid]} {pid} t{tm} mean {a.mean():.3f} vs t0 {base.mean():.3f} delta {a.mean()-base.mean():.3f} welch_t {t:.2f} p {p:.6g}")

    print("\n=== GSE38072 rat skin carrageenan vs untreated ===")
    probes = {
        "merck-NM_017043_at": "Ptgs1",
        "merck-NM_017232_at": "Ptgs2",
        "merck-ENSRNOT00000003567_a_at": "Ptgs2_second",
    }
    samples, rows = load_matrix("/app/analysis/data/geo/GSE38072_series_matrix.txt.gz", probes)
    for pid, arr in rows.items():
        a, b = arr[:5], arr[5:]
        t, p = welch(np.log2(a), np.log2(b))
        print(f"{probes[pid]} {pid} ctrl_mean {a.mean():.2f} cgn_mean {b.mean():.2f} log2_delta {np.log2(b).mean()-np.log2(a).mean():.3f} welch_t {t:.2f} p {p:.6g}")

    print("\n=== GSE34673 mouse hypothalamus LPS vs saline, WT ===")
    probes = {
        "10350516": "Ptgs2", "10471721": "Ptgs1", "10481518": "Ptges", "10487597": "Il1b", "10520452": "Il6",
    }
    # indices from sample metadata: WT saline 5,7,10,18; WT LPS 1,2,4,8,9,11,16
    samples, rows = load_matrix("/app/analysis/data/geo/GSE34673_series_matrix.txt.gz", probes)
    wt_sal = [5, 7, 10, 18]
    wt_lps = [1, 2, 4, 8, 9, 11, 16]
    ko_sal = [6, 12, 20, 21]
    ko_lps = [0, 3, 13, 14, 15, 17, 19]
    for pid, arr in rows.items():
        for label, a_ix, b_ix in (
            ("WT_LPS_vs_saline", wt_sal, wt_lps),
            ("KO_LPS_vs_saline", ko_sal, ko_lps),
        ):
            a, b = arr[a_ix], arr[b_ix]
            t, p = welch(a, b)
            u, pu = stats.mannwhitneyu(b, a, alternative="two-sided")
            print(f"{probes[pid]} {label} n {len(a)}/{len(b)} mean {a.mean():.3f}->{b.mean():.3f} delta {b.mean()-a.mean():.3f} welch_p {p:.6g} mwu_p {pu:.6g}")

    print("\n=== GSE161764 mouse DRG counts after carrageenan ===")
    path = "/app/analysis/data/geo/GSE161764_counts.txt.gz"
    want = {"Ptgs1", "Ptgs2", "Ptges", "Il1b", "Tnf"}
    found = {}
    libs = np.zeros(8)
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            parts = line.rstrip("\n").split("\t")
            vals = np.array([float(x) for x in parts[6:14]])
            libs += vals
            if parts[0] in want:
                found[parts[0]] = vals
    for g, c in found.items():
        cpm = c / libs * 1e6
        def fc(i, j):
            return (cpm[i].mean() + 0.01) / (cpm[j].mean() + 0.01)
        print(f"{g} CPM D0 {cpm[0:2].mean():.3f} D1 {cpm[2:4].mean():.3f} D3 {cpm[4:6].mean():.3f} FC_D1 {fc(slice(2,4), slice(0,2)):.2f} FC_D3 {fc(slice(4,6), slice(0,2)):.2f}")

if __name__ == "__main__":
    main()
