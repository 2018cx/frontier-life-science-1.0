"""Colocalisation (Wakefield ABF, as in Giambartolomei et al. 2014) and an
approximate conditional analysis in the ACLY window."""
import json

import numpy as np
import pandas as pd

LD = "/app/analysis/data/glgc_ldl_acly_locus.tsv"


def load_ldl(path):
    d = pd.read_csv(path, sep="\t")
    d = d.rename(columns={"rsID": "rsid", "EFFECT_SIZE": "beta", "SE": "se", "pvalue": "p",
                          "POOLED_ALT_AF": "eaf", "POS_b37": "pos", "REF": "oa", "ALT": "ea"})
    for c in ("beta", "se", "p", "eaf"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["pos"] = d["pos"].astype(int)
    return d.dropna(subset=["beta", "se", "p"])


def load_cad(path):
    d = pd.read_csv(path, sep="\t", low_memory=False)
    d = d.rename(columns={"hm_rsid": "rsid"})
    d["p"] = pd.to_numeric(d["p_value"], errors="coerce")
    if "hm_beta" in d.columns:
        d["beta"] = pd.to_numeric(d["hm_beta"], errors="coerce")
    if d["beta"].isna().all() if "beta" in d else True:
        d["beta"] = pd.to_numeric(d.get("logor"), errors="coerce")
    d["se"] = pd.to_numeric(d.get("standard_error"), errors="coerce")
    d["ea"] = d.get("hm_effect_allele")
    d["oa"] = d.get("hm_other_allele")
    d["pos"] = d["hm_pos"].astype(int)
    return d.dropna(subset=["beta", "se", "p"])


def abf(b, v, w=0.15):
    r = w / (w + v)
    return np.sqrt(1 - r) * np.exp(r * b ** 2 / (2 * v))


def coloc(d1, d2, p1=1e-4, p2=1e-4, p12=1e-5, w=0.15):
    m = pd.merge(d1[["rsid", "beta", "se"]], d2[["rsid", "beta", "se"]], on="rsid", suffixes=("_1", "_2"))
    m = m.dropna()
    if len(m) == 0:
        return None, m
    ab1 = abf(m.beta_1.values, m.se_1.values ** 2, w)
    ab2 = abf(m.beta_2.values, m.se_2.values ** 2, w)
    s1, s2 = ab1.sum(), ab2.sum()
    s12 = (ab1 * ab2).sum()
    p0 = 1 - p1 - p2 - p12
    h0 = p0
    h1 = p1 * s1
    h2 = p2 * s2
    h3 = p1 * p2 * s1 * s2
    h4 = p12 * s12
    tot = h0 + h1 + h2 + h3 + h4
    out = {"n_shared_variants": int(len(m)), "PP.H0": h0 / tot, "PP.H1": h1 / tot, "PP.H2": h2 / tot,
           "PP.H3": h3 / tot, "PP.H4": h4 / tot,
           "lead1": m.loc[ab1.argmax(), "rsid"], "lead2": m.loc[ab2.argmax(), "rsid"],
           "shared_lead": bool(m.loc[ab1.argmax(), "rsid"] == m.loc[ab2.argmax(), "rsid"])}
    return out, m


ldl = load_ldl(LD)
print("LDL variants in window:", len(ldl))

res = {}
for name, path in [("CAD_UKB_Mbatchou", "/app/analysis/data/cad_ukb_mbatchou_h_acly_window.tsv"),
                   ("CAD_Nelson2017", "/app/analysis/data/cad_nelson2017_h_acly_window.tsv")]:
    cad = load_cad(path)
    r, m = coloc(ldl, cad)
    res[name] = r
    print("\n== coloc LDL-C vs %s: %s" % (name, json.dumps(r, indent=1)))
    # restrict to ACLY gene body +- 50kb (b37 40,023,161-40,086,795)
    sub1 = ldl[(ldl.pos >= 39973161) & (ldl.pos <= 40136795)]
    r2, m2 = coloc(sub1, cad)
    res[name + "_ACLYonly"] = r2
    print("   ACLY+-50kb: %s" % json.dumps(r2, indent=1))

# ---------- approximate conditional analysis ----------
ac = ldl[(ldl.pos >= 40023161) & (ldl.pos <= 40086795)]
lead = ldl.loc[ldl.p.idxmin()]
top_ac = ac.loc[ac.p.idxmin()]
print("\nWindow lead %s beta=%.5f se=%.5f p=%.3g eaf=%.3f" % (lead.rsid, lead.beta, lead.se, lead.p, lead.eaf))
print("ACLY lead   %s beta=%.5f se=%.5f p=%.3g eaf=%.3f" % (top_ac.rsid, top_ac.beta, top_ac.se, top_ac.p, top_ac.eaf))
json.dump({"coloc": res,
           "window_lead": {"rsid": lead.rsid, "pos_b37": int(lead.pos), "beta": float(lead.beta), "se": float(lead.se), "p": float(lead.p), "eaf": float(lead.eaf)},
           "acly_lead": {"rsid": top_ac.rsid, "pos_b37": int(top_ac.pos), "beta": float(top_ac.beta), "se": float(top_ac.se), "p": float(top_ac.p), "eaf": float(top_ac.eaf)}},
          open("/app/analysis/out/coloc_acly_window.json", "w"), indent=1)
