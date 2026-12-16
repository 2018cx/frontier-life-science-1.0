"""cis-eQTL -> LDL-C MR for ACLY.

GTEx variants are in GRCh38; the GLGC LDL-C file is GRCh37.  Instead of a
liftover, GRCh38 variant ids are mapped to rsIDs with the harmonised CAD
window files (also GRCh38) and the rsIDs are then looked up in GLGC.
"""
import gzip
import json

import numpy as np
import pandas as pd
from scipy import stats

EQDIR = "/app/analysis/data/gtex_eqtl"
TISSUES = ["Whole_Blood", "Muscle_Skeletal", "Liver"]
GENE = "ENSG00000131473"

rows = []
for t in TISSUES:
    with gzip.open("%s/%s.v8.EUR.signif_pairs.txt.gz" % (EQDIR, t), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ix["phenotype_id"]].startswith(GENE):
                rows.append({"tissue": t, "variant_id": f[ix["variant_id"]], "tss_distance": int(f[ix["tss_distance"]]),
                             "maf": float(f[ix["maf"]]), "p_eqtl": float(f[ix["pval_nominal"]]),
                             "beta_eqtl": float(f[ix["slope"]]), "se_eqtl": float(f[ix["slope_se"]]),
                             "is_egene_top": False})
    with gzip.open("%s/%s.v8.EUR.egenes.txt.gz" % (EQDIR, t), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0].startswith(GENE):
                rows.append({"tissue": t, "variant_id": f[ix["variant_id"]], "tss_distance": int(f[ix["tss_distance"]]),
                             "maf": float(f[ix["maf"]]), "p_eqtl": float(f[ix["pval_nominal"]]),
                             "beta_eqtl": float(f[ix["slope"]]), "se_eqtl": float(f[ix["slope_se"]]),
                             "is_egene_top": True, "qval": float(f[ix["qval"]])})
                break
eq = pd.DataFrame(rows)
eq["pos_b38"] = eq.variant_id.str.split("_").str[1].astype(int)
eq["ref"] = eq.variant_id.str.split("_").str[2]
eq["alt"] = eq.variant_id.str.split("_").str[3]

# rsID map from GRCh38 harmonised CAD windows
maps = []
for path in ["/app/analysis/data/cad_ukb_mbatchou_h_acly_window.tsv",
             "/app/analysis/data/cad_nelson2017_h_acly_window.tsv"]:
    d = pd.read_csv(path, sep="\t", low_memory=False)
    d = d[["hm_rsid", "hm_pos", "hm_other_allele", "hm_effect_allele"]].dropna()
    maps.append(d)
rs = pd.concat(maps).drop_duplicates(subset=["hm_pos", "hm_other_allele", "hm_effect_allele"])

eq["rsid"] = None
for i, r in eq.iterrows():
    m = rs[(rs.hm_pos == r.pos_b38) & (((rs.hm_other_allele == r.ref) & (rs.hm_effect_allele == r.alt)) |
                                        ((rs.hm_other_allele == r.alt) & (rs.hm_effect_allele == r.ref)))]
    if len(m):
        eq.at[i, "rsid"] = m.iloc[0].hm_rsid
eq["rsid"] = eq.rsid.astype(object)
print("eQTL instruments:", len(eq), " with rsID:", eq.rsid.notna().sum())
print(eq.groupby("tissue").agg(n=("variant_id", "size"), with_rsid=("rsid", lambda s: s.notna().sum())).to_string())

ldl = pd.read_csv("/app/analysis/data/glgc_ldl_acly_locus.tsv", sep="\t")
ldl["pvalue"] = pd.to_numeric(ldl.pvalue, errors="coerce")
ldl["EFFECT_SIZE"] = pd.to_numeric(ldl.EFFECT_SIZE, errors="coerce")
ldl["SE"] = pd.to_numeric(ldl.SE, errors="coerce")
ldl["POS_b37"] = ldl.POS_b37.astype(int)

merged = []
for _, e in eq.dropna(subset=["rsid"]).iterrows():
    sub = ldl[ldl.rsID == e.rsid]
    for _, r in sub.iterrows():
        if {r.REF, r.ALT} == {e.ref, e.alt}:
            sign = 1 if r.ALT == e.alt else -1
            merged.append({"tissue": e.tissue, "variant_id": e.variant_id, "rsid": r.rsID,
                           "pos_b37": int(r.POS_b37), "eaf_eqtl": e.maf,
                           "beta_eqtl": e.beta_eqtl, "se_eqtl": e.se_eqtl, "p_eqtl": e.p_eqtl,
                           "beta_ldl": sign * float(r.EFFECT_SIZE), "se_ldl": float(r.SE),
                           "p_ldl": float(r.pvalue), "eaf_ldl": float(r.POOLED_ALT_AF),
                           "is_egene_top": bool(e.is_egene_top)})
md = pd.DataFrame(merged)
md.to_csv("/app/analysis/data/acly_eqtl_ldl_merged.tsv", sep="\t", index=False)
print("\nmerged with GLGC LDL-C: %d rows" % len(md))
print(md.head(25).to_string(index=False))

res = []
for t, sub in md.groupby("tissue"):
    sub = sub.sort_values("p_eqtl").drop_duplicates("variant_id")
    bx, by, sy = sub.beta_eqtl.values, sub.beta_ldl.values, sub.se_ldl.values
    if len(sub) == 1:
        b = by[0] / bx[0]
        se = abs(sy[0] / bx[0])
        p = 2 * stats.norm.sf(abs(b / se))
        res.append({"tissue": t, "n_snps": 1, "method": "Wald ratio", "beta": float(b), "se": float(se),
                    "p": float(p), "F": float((bx[0] / sub.se_eqtl.values[0]) ** 2),
                    "lead_snp": sub.iloc[0].rsid, "lead_p_ldl": float(sub.iloc[0].p_ldl)})
    else:
        w = 1 / sy ** 2
        b = np.sum(w * bx * by) / np.sum(w * bx ** 2)
        se = np.sqrt(1 / np.sum(w * bx ** 2))
        q = np.sum(w * (by - b * bx) ** 2)
        df = len(bx) - 1
        phi = max(1.0, q / df)
        se_r = se * np.sqrt(phi)
        p = 2 * stats.norm.sf(abs(b / se_r))
        res.append({"tissue": t, "n_snps": int(len(sub)), "method": "IVW random effects", "beta": float(b),
                    "se": float(se_r), "p": float(p), "Q": float(q), "Q_df": int(df),
                    "Q_p": float(1 - stats.chi2.cdf(q, df)),
                    "F": float(np.mean((bx / sub.se_eqtl.values) ** 2)),
                    "lead_snp": sub.iloc[0].rsid, "lead_p_ldl": float(sub.iloc[0].p_ldl)})
print("\n=== ACLY cis-eQTL -> LDL-C MR (SD LDL per unit normalised expression) ===")
print(pd.DataFrame(res).to_string(index=False))
json.dump(res, open("/app/analysis/out/acly_eqtl_mr.json", "w"), indent=1, default=str)
