#!/usr/bin/env python3
"""Minimum p in multisite-chronic-pain summary statistics around PTGS1/PTGS2."""
WINDOWS = {
    "PTGS2_chr1": ("/app/analysis/data/gwas/mcp_ptgs2_chr1.tsv", 186671790, 186680423),
    "PTGS1_chr9": ("/app/analysis/data/gwas/mcp_ptgs1_chr9.tsv", 122370532, 122395703),
}

def load(path):
    rows = []
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(header):
                continue
            d = dict(zip(header, p))
            try:
                rows.append((
                    int(float(d["BP"])), d["SNP"], float(d["A1FREQ"]),
                    float(d["BETA"]), float(d["SE"]), float(d["P_BOLT_LMM"]),
                ))
            except ValueError:
                continue
    return rows

def main():
    for name, (path, g0, g1) in WINDOWS.items():
        rows = load(path)
        print(f"\n{name} n_snps_in_file {len(rows)} gene {g0}-{g1}")
        for win in (0, 10000, 50000, 250000):
            sub = [r for r in rows if g0 - win <= r[0] <= g1 + win]
            best = min(sub, key=lambda r: r[5])
            m = len(sub)
            bonf = min(1.0, best[5] * m)
            inside = "inside" if g0 <= best[0] <= g1 else (
                f"{g0-best[0]} bp upstream" if best[0] < g0 else f"{best[0]-g1} bp downstream"
            )
            print(
                f"  +/-{win} n={m} best {best[1]} bp={best[0]} ({inside}) "
                f"beta={best[3]:.5f} se={best[4]:.5f} freq={best[2]:.3f} "
                f"p={best[5]:.6g} bonferroni={bonf:.6g}"
            )

if __name__ == "__main__":
    main()
