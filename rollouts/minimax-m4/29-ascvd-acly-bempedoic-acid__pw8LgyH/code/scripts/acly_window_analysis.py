"""ACLY-window analysis: LDL-C lead variants vs CAD, and LD structure."""
import json

import numpy as np
import pandas as pd

ldl = pd.read_csv("/app/analysis/data/glgc_ldl_acly_locus.tsv", sep="\t")
ldl["pvalue"] = ldl.pvalue.astype(float)
ldl["EFFECT_SIZE"] = pd.to_numeric(ldl.EFFECT_SIZE, errors="coerce")
ldl["SE"] = pd.to_numeric(ldl.SE, errors="coerce")
ldl["POS_b37"] = ldl.POS_b37.astype(int)

ac = ldl[(ldl.POS_b37 >= 40023161) & (ldl.POS_b37 <= 40086795)]
lead_window = ldl.loc[ldl.pvalue.idxmin()]
lead_acly = ac.loc[ac.pvalue.idxmin()]
print("LDL-C window lead:", lead_window.rsID, lead_window.POS_b37, "beta=%.4f se=%.4f p=%.3g eaf=%.3f" %
      (lead_window.EFFECT_SIZE, lead_window.SE, lead_window.pvalue, lead_window.POOLED_ALT_AF))
print("LDL-C lead inside ACLY gene body:", lead_acly.rsID, lead_acly.POS_b37, "beta=%.4f se=%.4f p=%.3g eaf=%.3f" %
      (lead_acly.EFFECT_SIZE, lead_acly.SE, lead_acly.pvalue, lead_acly.POOLED_ALT_AF))

targets = [lead_window.rsID, lead_acly.rsID]
top_acly = ac.nsmallest(10, "pvalue").rsID.tolist()
targets += top_acly
targets = list(dict.fromkeys(targets))

out = {"ldl": {r.rsID: {"pos_b37": int(r.POS_b37), "ref": r.REF, "alt": r.ALT, "eaf": float(r.POOLED_ALT_AF),
                         "beta": float(r.EFFECT_SIZE), "se": float(r.SE), "p": float(r.pvalue)}
              for _, r in ldl[ldl.rsID.isin(targets)].iterrows()}}

for name, path in [("CAD_UKB_Mbatchou", "/app/analysis/data/cad_ukb_mbatchou_h_acly_window.tsv"),
                   ("CAD_Nelson2017", "/app/analysis/data/cad_nelson2017_h_acly_window.tsv")]:
    df = pd.read_csv(path, sep="\t", low_memory=False)
    df["p_value"] = pd.to_numeric(df.p_value, errors="coerce")
    sub = df[df.hm_rsid.isin(targets)]
    res = {}
    for _, r in sub.iterrows():
        beta = r.hm_beta
        if pd.isna(beta):
            beta = r.get("logor", np.nan)
        se = r.get("standard_error", np.nan)
        res[r.hm_rsid] = {"pos_b38": int(r.hm_pos), "ea": r.hm_effect_allele, "oa": r.hm_other_allele,
                          "beta": None if pd.isna(beta) else float(beta),
                          "se": None if pd.isna(se) else float(se),
                          "p": float(r.p_value) if pd.notna(r.p_value) else None}
    out[name] = res
    print("\n%s:" % name)
    for k, v in res.items():
        print("   %-14s pos38=%d beta=%s se=%s p=%.3g" % (k, v["pos_b38"], v["beta"], v["se"], v["p"]))

json.dump(out, open("/app/analysis/out/acly_window_variants.json", "w"), indent=1)
