import json, re, pandas as pd, numpy as np
from scipy import stats
d = json.load(open("data/gnomad_gla_variants.json"))["data"]["gene"]["variants"]
rows=[]
for v in d:
    tc = v.get("transcript_consequence") or {}
    ac=an=0
    for src in ("exome","genome"):
        if v.get(src): ac+=v[src]["ac"]; an+=v[src]["an"]
    rows.append(dict(vid=v["variant_id"], consequence=v["consequence"],
        hgvsp=tc.get("hgvsp"), major=tc.get("major_consequence"), lof=tc.get("lof"),
        ac=ac, an=an, af=(ac/an if an else 0)))
g = pd.DataFrame(rows)
g.to_csv("results/gnomad_gla_variants.csv", index=False)
print("consequence counts:\n", g.major.value_counts().head(12).to_string())
lof = g[g.lof=="HC"]
print("\nhigh-confidence LoF variants in gnomAD:", len(lof), lof[["vid","hgvsp","ac","af"]].to_string(index=False))
mis = g[g.major=="missense_variant"].copy()
mis["pos"] = mis.hgvsp.str.extract(r"p\.[A-Z][a-z]{2}(\d+)[A-Z][a-z]{2}").astype("Int64")
print("\nmissense variants:", len(mis), "unique residues:", mis.pos.nunique())
for thr in (0, 1e-6, 1e-5, 1e-4):
    sub = mis[mis.af>thr]
    print(f"AF>{thr:.0e}: {len(sub)} variants, {sub.pos.nunique()} residues")
# structural comparison
f = pd.read_csv("results/residue_features_labeled.csv")
m = f[f.res.between(32,421)].copy()
tol_pos = set(mis[mis.af>0].pos.dropna().astype(int))
common_pos = set(mis.pos.dropna().astype(int))
plp_pos = set(m[m.has_PLP_missense].res)
m["gnomad_missense"] = m.res.isin(common_pos)
m["gnomad_tolerated_AF1e5"] = m.res.isin(set(mis[mis.af>1e-5].pos.dropna().astype(int)))
print("\nresidues with any gnomAD missense:", len(common_pos & set(m.res)),
      "| AF>1e-5:", (m.gnomad_tolerated_AF1e5).sum())
print("overlap gnomAD-missense residues & ClinVar P/LP residues:", len(common_pos & plp_pos))
for label, flag in [("gnomAD any-missense","gnomad_missense"),("gnomAD AF>1e-5","gnomad_tolerated_AF1e5")]:
    sub = m[m[flag]]; rest = m[~m[flag]]
    u,pv = stats.mannwhitneyu(sub.rel_sasa, rest.rel_sasa, alternative="greater")
    u2,pv2 = stats.mannwhitneyu(sub.dist_DGJ, rest.dist_DGJ, alternative="greater")
    print(f"\n{label}: n={len(sub)} median relSASA={sub.rel_sasa.median():.3f} (others {rest.rel_sasa.median():.3f}) MW p={pv:.2e}")
    print(f"  median dist DGJ={sub.dist_DGJ.median():.1f}A (others {rest.dist_DGJ.median():.1f}A) MW p={pv2:.2e}; fraction buried={ (sub.rel_sasa<0.10).mean():.2f} vs {(rest.rel_sasa<0.10).mean():.2f}")
# direct 3-way: P/LP-only, gnomAD-only, both, neither
m["set"] = np.select([
    m.has_PLP_missense & m.gnomad_missense,
    m.has_PLP_missense & ~m.gnomad_missense,
    ~m.has_PLP_missense & m.gnomad_missense],
    ["both","ClinVar P/LP only","gnomAD only"], default="neither")
print("\n", m.groupby("set").agg(n=("res","size"), med_relSASA=("rel_sasa","median"), med_distDGJ=("dist_DGJ","median"), frac_buried=("rel_sasa", lambda x:(x<0.10).mean())).round(3).to_string())
m.to_csv("results/residue_features_final.csv", index=False)
