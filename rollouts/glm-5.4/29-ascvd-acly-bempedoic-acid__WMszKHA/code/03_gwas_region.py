"""Link 1 (human genetics): LDL-cholesterol GWAS at the ACLY locus.
Inputs: GCST90018961 (Sakaue/Kanai 2021, LDL-C, N=343,621 EUR + 72,866 EAS; GRCh37) and GCST002222
(Global Lipids Genetics Consortium 2013 joint analysis, LDL-C, N~93k; GRCh37).  Only per-variant summary
statistics are used (no curated association records).  Coordinates are lifted GRCh37->GRCh38 with the UCSC
chain.  Outputs: regional association at ACLY, ACAT-V gene-level test, and counts of genome-wide-significant
SNPs on chr17 as a positive control for the pipeline."""
import gzip, numpy as np, pandas as pd, json
from liftover import LiftOver
from scipy import stats
lo = LiftOver("/app/data/raw/hg19ToHg38.over.chain.gz")
ACLY = (41866916, 41930551)  # GRCh38, Ensembl ENSG00000131473
def load_kanai():
    rows = []
    with gzip.open("/app/data/raw/gwas/Kanai_LDL_GRCh37.tsv.gz", "rt") as fh:
        next(fh)
        for l in fh:
            p = l.split("\t")
            if p[0] == "17" and 39_200_000 <= int(p[1]) <= 41_300_000: rows.append(p[:8])
    df = pd.DataFrame(rows, columns=["chr", "pos37", "ea", "oa", "eaf", "beta", "se", "p"]); return df
def load_glgc():
    rows = []
    with gzip.open("/app/data/raw/gwas/GCST002222_LDL.txt.gz", "rt") as fh:
        next(fh)
        for l in fh:
            p = l.rstrip("\n").split("\t")
            p[1] = p[1].split(":")[1]
            if p[0].startswith("chr17:") and 39_200_000 <= int(p[1]) <= 41_300_000: rows.append(p)
    return pd.DataFrame(rows, columns=["snp36", "pos37", "rsid", "a1", "a2", "beta", "se", "N", "p", "eaf"])
def lift(df):
    pos = []
    for x in df.pos37.astype(int):
        try: r = lo.convert_coordinate("chr17", int(x) - 1)[0]; pos.append(r[1] + 1 if r[2] == "+" else np.nan)
        except Exception: pos.append(np.nan)
    return np.array(pos)
k = load_kanai(); k["pos38"] = lift(k); k = k.dropna(subset=["pos38", "beta", "se", "p"])
k[["beta", "se", "p", "eaf"]] = k[["beta", "se", "p", "eaf"]].astype(float); k["pos38"] = k.pos38.astype(int)
g = load_glgc(); g["pos38"] = lift(g); g = g.dropna(subset=["pos38", "beta", "se", "p"])
for c in ["beta", "se", "p", "eaf", "pos38"]: g[c] = pd.to_numeric(g[c], errors="coerce")
g = g.dropna(subset=["pos38", "beta", "se", "p"]); g["pos38"] = g.pos38.astype(int)
print("Kanai chr17 window variants:", len(k), " GLGC:", len(g))
def region(df, label, flank):
    m = (df.pos38 >= ACLY[0] - flank) & (df.pos38 <= ACLY[1] + flank); sub = df[m]
    top = sub.loc[sub.p.idxmin()] if len(sub) else None
    return {"dataset": label, "window": f"ACLY +/- {flank} bp", "n_variants": len(sub), "min_p": float(top.p) if len(sub) else None,
            "top_pos38": int(top.pos38) if len(sub) else None, "top_ea/oa": f"{top.ea}/{top.oa}" if len(sub) and "ea" in sub else "", "top_beta": float(top.beta) if len(sub) else None,
            "top_se": float(top.se) if len(sub) else None, "top_eaf": float(top.eaf) if len(sub) else None, "n_p_lt_5e-8": int((sub.p < 5e-8).sum()) if len(sub) else 0,
            "n_p_lt_1e-4": int((sub.p < 1e-4).sum()) if len(sub) else 0}
rows = []
for df, lab in [(k, "GCST90018961 LDL-C"), (g, "GCST002222 LDL-C (GLGC 2013)")]:
    for flank in [0, 10000, 50000, 100000, 500000, 1000000]: rows.append(region(df, lab, flank))
reg = pd.DataFrame(rows); pd.set_option("display.width", 250); print(reg.to_string())
reg.to_csv("/app/analysis/tables/gwas_aclay_region.csv", index=False)
# ACAT-V gene-level test (Liu et al. 2019) within ACLY +/- 10 kb
def acat(df, flank=10000):
    sub = df[(df.pos38 >= ACLY[0] - flank) & (df.pos38 <= ACLY[1] + flank)].copy()
    maf = np.minimum(sub.eaf, 1 - sub.eaf); w = stats.beta.pdf(maf, 1, 25) * sub.se.values ** 2
    # convert two-sided p and sign of beta to one-sided p-values for ACAT
    z = stats.norm.isf(sub.p.values / 2) * np.sign(sub.beta.values); p1 = stats.norm.sf(z)
    T = (w * np.tan((0.5 - p1) * np.pi)).sum() / np.sqrt((w ** 2).sum()); return 2 * stats.cauchy.sf(abs(T)), len(sub)
for df, lab in [(k, "GCST90018961"), (g, "GCST002222")]:
    p, n = acat(df); print(f"ACAT-V ACLY +/-10kb {lab}: p={p:.3g} over {n} variants")
# positive control for pipeline: genome-wide significant SNPs anywhere on chr17 (parse full chr17)
sig = []; allp = []
with gzip.open("/app/data/raw/gwas/Kanai_LDL_GRCh37.tsv.gz", "rt") as fh:
    next(fh)
    for l in fh:
        p = l.split("\t")
        if p[0] == "17":
            try: pv = float(p[7])
            except: continue
            allp.append(pv)
            if pv < 5e-8: sig.append((int(p[1]), pv, p[2], p[3], float(p[5])))
allp = np.array(allp); print(f"chr17 variants tested: {len(allp)}; SNPs with p<5e-8 on chr17: {len(sig)}")
sig = sorted(sig, key=lambda x: x[1]); print("top 10 chr17 hits (GRCh37 pos, p, ea, oa, beta):", [(s[0], f"{s[1]:.1e}", s[2], s[3], s[4]) for s in sig[:10]])
json.dump({"chr17_variants": int(len(allp)), "chr17_n_p_lt_5e-8": len(sig), "top10": sig[:10], "ACAT": {lab: acat(df)[0] for df, lab in [(k, "GCST90018961"), (g, "GCST002222")]}}, open("/app/analysis/tables/gwas_controls.json", "w"), indent=1)
k.to_csv("/app/analysis/tables/gwas_kanai_chr17_window.csv", index=False); g.to_csv("/app/analysis/tables/gwas_glgc_chr17_window.csv", index=False)
