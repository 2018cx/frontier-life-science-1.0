"""Parse the raw ClinVar VCV XML into a per-variant table for TTR and join it to
gnomAD v4 allele counts (by GRCh38 chromosome-position-ref-alt id)."""
import json
import xml.etree.ElementTree as ET

import pandas as pd

raw = open("/app/data/raw/clinvar/TTR_clinvar_vcv.xml").read()
root = ET.fromstring(raw)
rows = []
for va in root.iter("VariationArchive"):
    genes = {g.get("Symbol") for g in va.iter("Gene")}
    if "TTR" not in genes:
        continue
    cl = va.find("ClassifiedRecord")
    if cl is None:
        continue
    allele = cl.find("SimpleAllele")
    loc = None
    for sl in allele.findall("Location/SequenceLocation"):
        if sl.get("Assembly") == "GRCh38":
            loc = sl
    pchange = allele.findtext("ProteinChange")
    vtype = allele.findtext("VariantType")
    gcls = []
    review = []
    for gc in cl.findall("GermlineClassification"):
        gcls.append(gc.findtext("Description"))
        review.append(gc.findtext("ReviewStatus"))
    traits = sorted({t.findtext("Name/ElementValue")
                     for t in cl.findall("ConditionList/TraitSet/Trait")
                     if t.find("Name/ElementValue") is not None})
    rows.append({
        "variation_id": va.get("VariationID"), "accession": va.get("Accession"),
        "name": va.get("VariationName"), "protein_change": pchange, "type": vtype,
        "record_status": va.findtext("RecordStatus"),
        "last_evaluated": va.findtext("DateLastUpdated"),
        "chrom": loc.get("Chr") if loc is not None else None,
        "pos": int(loc.get("positionVCF")) if loc is not None else None,
        "ref": loc.get("referenceAlleleVCF") if loc is not None else None,
        "alt": loc.get("alternateAlleleVCF") if loc is not None else None,
        "classification": ";".join(gcls), "review_status": ";".join(review),
        "n_submitters": va.get("NumberOfSubmitters"), "traits": ";".join(traits)})
cv = pd.DataFrame(rows)
cv["variant_id"] = cv.apply(lambda r: f"{r.chrom}-{r.pos}-{r.ref}-{r.alt}", axis=1)
cv.to_csv("/app/analysis/tables/clinvar_TTR_all.csv", index=False)
print("TTR ClinVar records:", len(cv))
print(cv.groupby(["record_status", "type"]).size().to_string())
print("\nrecord_status=current, classification counts:")
print(cv[cv.record_status == "current"].classification.value_counts().to_string())

# gnomAD join
g = json.load(open("/app/data/raw/gnomad/TTR_gnomad_r4_variants.json"))["data"]["gene"]["variants"]
gr = []
for v in g:
    gen = v["genome"] or {}
    pops = {p["id"]: (p["ac"], p["an"]) for p in gen.get("populations", [])}
    pm = max(((ac, an, k) for k, (ac, an) in pops.items() if an and ac),
             key=lambda x: x[0] / x[1], default=(0, 1, "none"))
    gr.append({"variant_id": v["variant_id"], "rsid": v["rsid"], "consequence": v["consequence"],
               "ac": gen.get("ac"), "an": gen.get("an"), "af": gen.get("af"),
               "ac_hom": gen.get("ac_hom"), "popmax": pm[2], "popmax_af": pm[0] / pm[1],
               "afr_ac": pops.get("afr", (None, None))[0], "afr_an": pops.get("afr", (None, None))[1],
               "eur_ac": pops.get("nfe", (None, None))[0]})
gn = pd.DataFrame(gr)
gn.to_csv("/app/analysis/tables/gnomad_TTR_all.csv", index=False)
print("\ngnomAD TTR variants:", len(gn), " missense:", (gn.consequence == "missense_variant").sum())
print("gnomAD missense with ac>=1:", ((gn.consequence == "missense_variant") & (gn.ac.fillna(0) >= 1)).sum())
m = cv.merge(gn, on="variant_id", how="left")
m.to_csv("/app/analysis/tables/clinvar_gnomad_TTR_joined.csv", index=False)
miss = m[(m.type == "single nucleotide variant") & m.protein_change.notna()]
print("\nmissense (protein change) records joined to gnomAD:",
      miss.af.notna().sum(), "of", len(miss))
