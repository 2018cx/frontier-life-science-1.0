"""Map TTR variants onto the tetramer structure.
Variant sets
  disease : UniProt P02766 natural variants whose description names a disease
            (AMYLD1 / amyloidosis / DTTRH / CTS1) -> positions 25-147 numbering
  population : gnomAD v4 missense variants, matched to UniProt by dbSNP rsid,
            grouped by allele frequency
Structural descriptors per residue from 04_structure.py (burial in tetramer).
Also joins ClinVar when /app/analysis/tables/clinvar_TTR_all.csv exists."""
import json
import os
import re

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

T = "/app/analysis/tables"
up = json.load(open("/app/data/raw/uniprot/P02766.json"))
fullseq = up["sequence"]["value"]
sig = [f for f in up["features"] if f["type"] == "Signal"][0]
OFF = sig["location"]["end"]["value"]  # mature pos = uniprot pos - OFF
rows = []
for f in up["features"]:
    if f["type"] != "Natural variant":
        continue
    a = f["alternativeSequence"]
    desc = f.get("description", "")
    rs = [x["id"] for x in f.get("featureCrossReferences", []) if x["database"] == "dbSNP"]
    rows.append({"uniprot_pos": f["location"]["start"]["value"], "mature_pos": f["location"]["start"]["value"] - OFF,
                 "wt": a["originalSequence"],
                 "alt": a["alternativeSequences"][0] if a["alternativeSequences"] else "=",
                 "disease": bool(re.search(r"AMYLD|amyloidosis|amyloid|DTTRH|CTS1", desc)),
                 "cardiomyopathy": "cardiomyopathy" in desc,
                 "rsid": rs[0] if rs else None, "description": desc})
uv = pd.DataFrame(rows)
uv = uv[(uv.wt.str.len() == 1) & (uv.alt.str.len() == 1)]
uv["label"] = uv.wt + uv.mature_pos.astype(str) + uv.alt
uv.to_csv(f"{T}/uniprot_TTR_variants.csv", index=False)
print("UniProt missense variants:", len(uv), " disease-annotated:", int(uv.disease.sum()),
      " with cardiomyopathy in description:", int(uv.cardiomyopathy.sum()))

if not os.path.exists(f"{T}/gnomad_TTR_all.csv"):
    g = json.load(open("/app/data/raw/gnomad/TTR_gnomad_r4_variants.json"))["data"]["gene"]["variants"]
    gr = []
    for v in g:
        gen = v["genome"] or {}
        pops = {p_["id"]: (p_["ac"], p_["an"]) for p_ in gen.get("populations", [])}
        pm = max(((ac, an, k) for k, (ac, an) in pops.items() if an and ac),
                 key=lambda x: x[0] / x[1], default=(0, 1, "none"))
        gr.append({"variant_id": v["variant_id"], "rsid": v["rsid"], "consequence": v["consequence"],
                   "ac": gen.get("ac"), "an": gen.get("an"), "af": gen.get("af"),
                   "popmax": pm[2], "popmax_af": pm[0] / pm[1],
                   "afr_ac": pops.get("afr", (None, None))[0], "afr_an": pops.get("afr", (None, None))[1]})
    pd.DataFrame(gr).to_csv(f"{T}/gnomad_TTR_all.csv", index=False)
gn = pd.read_csv(f"{T}/gnomad_TTR_all.csv")
gn = gn[gn.consequence == "missense_variant"].copy()
print("gnomAD missense:", len(gn), " with rsid:", gn.rsid.notna().sum())
# one row per rsid (max allele count) so the join stays one-to-one
g1 = gn.sort_values("ac").groupby("rsid", as_index=False)[["ac", "an", "af", "popmax", "popmax_af", "afr_ac", "afr_an"]].last()
m = uv.merge(g1, on="rsid", how="left")
print("UniProt variants matched to gnomAD by rsid:", m.af.notna().sum())
m["grp"] = np.where(m.disease, "disease", "uniprot_other")
print("\nAllele frequency by UniProt annotation (gnomAD v4, matched variants):")
print(m.dropna(subset=["af"]).groupby("grp").af.describe()[["count", "50%", "max"]].to_string())
print("\ndisease-annotated variants with gnomAD AF > 1e-4:")
print(m[m.disease & (m.af > 1e-4)][["label", "af", "popmax", "popmax_af", "description"]].to_string(index=False))

# ---------------- structural descriptors --------------------------------------
bur = None
for fn in sorted(os.listdir(T)):
    if fn.startswith("tetramer_residue_burial_"):
        bur = pd.read_csv(f"{T}/{fn}")
if bur is not None:
    d = m.merge(bur, left_on="mature_pos", right_on="resid", how="left")
    have = d.buried_total.notna()
    print("\nvariants with structural descriptors:", int(have.sum()), "of", len(d))
    dd = d[have]
    print("\nresidue class of each variant set:")
    tab = pd.crosstab(dd["class"], dd.grp)
    print(tab.to_string())
    bg = bur["class"].value_counts()
    print("\nbackground (all modelled residues):", bg.to_dict())
    dis = dd[dd.disease]
    oth = dd[~dd.disease]
    # one-sided Fisher: disease variants over-represented in core + dimer-dimer interface
    # (tetramer-stability-relevant positions) vs surface/dimer interface
    comm = dd[dd.af.fillna(0) >= 1e-3]
    stab = {"core", "dimer_dimer_interface"}
    def fis(sub):
        k = int(sub["class"].isin(stab).sum()); n = len(sub)
        K = int(bg[bg.index.isin(stab)].sum()); N = int(bg.sum())
        return stats.fisher_exact([[k, n - k], [K - k, N - K - (n - k)]], alternative="greater")
    for name, sub in (("disease-annotated", dis), ("other UniProt variants", oth), ("common population (gnomAD AF>=1e-3)", comm)):
        if len(sub):
            orr, pv = fis(sub)
            print(f"{name:38s} core or dimer-dimer interface: {int(sub['class'].isin(stab).sum())}/{len(sub)}"
                  f"  Fisher one-sided p={pv:.3g} odds={orr:.2f}")
    print("\ncommon population variants:", comm[["label", "af", "class", "disease"]].to_string(index=False))
    print("\ndisease-annotated variants by class:")
    for c in ("core", "dimer_dimer_interface", "dimer_interface", "surface"):
        print(f"  {c:22s}", sorted(dis[dis['class'] == c].label.tolist()))
    print("\nvariants in cardiomyopathy annotation by class:")
    cm = dd[dd.cardiomyopathy]
    print(cm[["label", "class", "rel_sasa_monomer", "buried_by_dimer_dimer", "buried_by_dimer_partner", "description"]].to_string(index=False))
    for col in ("rel_sasa_monomer", "rel_sasa_tetramer", "buried_by_dimer_dimer", "buried_by_dimer_partner"):
        a_ = dis[col].values; b_ = oth[col].values
        if len(a_) and len(b_):
            u_, p_ = stats.mannwhitneyu(a_, b_)
            print(f"{col:24s} disease median={np.nanmedian(a_):.3f} (n={len(a_)})  other median={np.nanmedian(b_):.3f} (n={len(b_)})  Mann-Whitney p={p_:.3g}")
    d.to_csv(f"{T}/variant_structure_map.csv", index=False)
else:
    print("no burial table yet")
