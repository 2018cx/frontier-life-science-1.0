"""cis-eQTL -> LDL-C Mendelian randomization for ACLY.

Instruments: GTEx v8 EUR significant cis-eQTLs for ACLY (whole blood, skeletal
muscle, liver) + the eGene top variant.  Variants are lifted from GRCh38 to
GRCh37 with the Ensembl assembly map and looked up in the GLGC LDL-C window.
"""
import gzip
import json

import numpy as np
import pandas as pd
import requests
from scipy import stats

import netutil

netutil.install()

EQDIR = "/app/analysis/data/gtex_eqtl"
TISSUES = ["Whole_Blood", "Muscle_Skeletal", "Liver"]
GENE = "ENSG00000131473"


def lift(pos_list):
    """GRCh38 -> GRCh37 via the Ensembl assembly map (GET, one region per call)."""
    out = {}
    for p in pos_list:
        u = "https://rest.ensembl.org/map/human/GRCh38/17:%d-%d:1/GRCh37?content-type=application/json" % (p, p)
        r = netutil.robust_get(u, tries=4, timeout=60)
        j = r.json()
        if isinstance(j, list) and j:
            out[p] = int(j[0]["mapped"]["start"])
    return out


eqtl_rows = []
for t in TISSUES:
    path = "%s/%s.v8.EUR.signif_pairs.txt.gz" % (EQDIR, t)
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[idx["phenotype_id"]].startswith(GENE):
                eqtl_rows.append({"tissue": t, "variant_id": f[idx["variant_id"]],
                                  "tss_distance": int(f[idx["tss_distance"]]),
                                  "maf": float(f[idx["maf"]]),
                                  "pval_nominal": float(f[idx["pval_nominal"]]),
                                  "slope": float(f[idx["slope"]]),
                                  "slope_se": float(f[idx["slope_se"]])})
    # eGene top variant
    path2 = "%s/%s.v8.EUR.egenes.txt.gz" % (EQDIR, t)
    with gzip.open(path2, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0].startswith(GENE):
                eqtl_rows.append({"tissue": t, "variant_id": f[idx["variant_id"]],
                                  "tss_distance": int(f[idx["tss_distance"]]),
                                  "maf": float(f[idx["maf"]]),
                                  "pval_nominal": float(f[idx["pval_nominal"]]),
                                  "slope": float(f[idx["slope"]]),
                                  "slope_se": float(f[idx["slope_se"]]),
                                  "is_egene_top": True, "qval": float(f[idx["qval"]])})
                break
eq = pd.DataFrame(eqtl_rows)
eq["pos_b38"] = eq.variant_id.str.split("_").str[1].astype(int)
eq["ref"] = eq.variant_id.str.split("_").str[2]
eq["alt"] = eq.variant_id.str.split("_").str[3]
lifted = lift(sorted(eq.pos_b38.unique().tolist()))
eq["pos_b37"] = eq.pos_b38.map(lifted)
print("eQTL instruments by tissue:")
print(eq.groupby("tissue").size().to_string())
print(eq.head(20).to_string(index=False))
eq.to_csv("/app/analysis/data/acly_eqtl_instruments.tsv", sep="\t", index=False)

# look up in GLGC LDL window
ldl = pd.read_csv("/app/analysis/data/glgc_ldl_acly_locus.tsv", sep="\t")
ldl["POS_b37"] = ldl.POS_b37.astype(int)
ldl["pvalue"] = pd.to_numeric(ldl.pvalue, errors="coerce")
ldl["EFFECT_SIZE"] = pd.to_numeric(ldl.EFFECT_SIZE, errors="coerce")
ldl["SE"] = pd.to_numeric(ldl.SE, errors="coerce")

merged = []
for _, e in eq.iterrows():
    sub = ldl[(ldl.POS_b37 == e.pos_b37)]
    for _, r in sub.iterrows():
        if {r.REF, r.ALT} == {e.ref, e.alt}:
            sign = 1 if r.ALT == e.alt else -1  # GLGC effect allele is ALT; eQTL slope is for alt
            merged.append({"tissue": e.tissue, "variant_id": e.variant_id, "rsid": r.rsID,
                           "pos_b37": int(r.POS_b37), "eaf_eqtl": e.maf,
                           "beta_eqtl": e.slope, "se_eqtl": e.slope_se, "p_eqtl": e.pval_nominal,
                           "beta_ldl": sign * float(r.EFFECT_SIZE), "se_ldl": float(r.SE),
                           "p_ldl": float(r.pvalue), "eaf_ldl": float(r.POOLED_ALT_AF),
                           "is_egene_top": e.get("is_egene_top", False)})
md = pd.DataFrame(merged)
md.to_csv("/app/analysis/data/acly_eqtl_ldl_merged.tsv", sep="\t", index=False)
print("\nmerged with GLGC LDL-C: %d rows" % len(md))
print(md.to_string(index=False))

# single-SNP Wald ratios + IVW per tissue
res = []
for t, sub in md.groupby("tissue"):
    if len(sub) == 0:
        continue
    # keep the most significant eQTL per variant (dedupe eGene top vs signif pair)
    sub = sub.sort_values("p_eqtl").drop_duplicates("variant_id")
    bx = sub.beta_eqtl.values
    by = sub.beta_ldl.values
    sy = sub.se_ldl.values
    w = 1 / sy ** 2
    if len(sub) == 1:
        b = by[0] / bx[0]
        se = abs(sy[0] / bx[0])
        p = 2 * stats.norm.sf(abs(b / se))
        res.append({"tissue": t, "n_snps": 1, "method": "Wald ratio", "beta": b, "se": se, "p": p,
                    "F": float((bx[0] / sub.se_eqtl.values[0]) ** 2)})
    else:
        b = np.sum(w * bx * by) / np.sum(w * bx ** 2)
        se = np.sqrt(1 / np.sum(w * bx ** 2))
        q = np.sum(w * (by - b * bx) ** 2)
        df = len(bx) - 1
        phi = max(1.0, q / df)
        se_r = se * np.sqrt(phi)
        p = 2 * stats.norm.sf(abs(b / se_r))
        res.append({"tissue": t, "n_snps": len(sub), "method": "IVW (random effects)", "beta": b,
                    "se": se_r, "p": p, "Q": q, "Q_df": df, "Q_p": 1 - stats.chi2.cdf(q, df),
                    "F": float(np.mean((bx / sub.se_eqtl.values) ** 2))})
print("\n=== cis-eQTL -> LDL-C MR ===")
print(pd.DataFrame(res).to_string(index=False))
json.dump(res, open("/app/analysis/out/acly_eqtl_mr.json", "w"), indent=1, default=str)
