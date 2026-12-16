#!/usr/bin/env python3
"""Parse raw ClinVar VCV XML records for PKLR into a flat variant table.

Uses only per-variant fields: identifier, sequence change, molecular consequence,
clinical significance with review status, and the reported condition names.
"""
import glob, os, re, json, csv
import xml.etree.ElementTree as ET

RAW = "/app/data/raw/clinvar"
OUT = "/app/analysis/tables"

def text(el, path):
    x = el.find(path)
    return x.text.strip() if x is not None and x.text else ""

def parse_record(rec):
    rows = []
    for sa in rec.findall("SimpleAllele"):
        vid = text(sa, "VariationID")
        name = text(sa, "Name")
        spdi = text(sa, "CanonicalSPDI")
        genes = [text(g, "Gene") for g in sa.findall("GeneList/Gene")]
        hgvs = {}
        for h in sa.findall("HGVSlist/HGVS"):
            t = text(h, "Type")
            hgvs.setdefault(t, []).append((text(h, "NucleotideExpression"), text(h, "ProteinExpression")))
        cons = [text(c, "Element") for c in sa.findall("MolecularConsequenceList/MolecularConsequence")]
        # condition -> significance
        for rcv in sa.findall("RCVList/VariantArchive"):
            acc = rcv.attrib.get("Acc")
            traits = [text(t, "Element") for t in rcv.findall("InterpretedConditionList/InterpretedCondition")]
            cs = rcv.find("ClinicalSignificance")
            if cs is None:
                continue
            desc = text(cs, "Description")
            last = cs.attrib.get("DateLastEvaluated", "")
            rev = text(cs, "ReviewStatus")
            rows.append(dict(variation_id=vid, name=name, spdi=spdi, genes=";".join(genes), rcv=acc,
                             trait=";".join(traits), significance=desc, date_last_evaluated=last, review_status=rev,
                             protein=";".join(p for _, p in hgvs.get("Protein", []) if p),
                             coding=";".join(n for n, _ in hgvs.get("CodingDNA", []) if n),
                             genomic=";".join(n for n, _ in hgvs.get("Genomic", []) if n),
                             consequence=";".join(cons)))
    return rows

def main():
    rows = []
    files = sorted(glob.glob(os.path.join(RAW, "clinvar_vcv_*.xml")))
    for f in files:
        root = ET.parse(f).getroot()
        for rec in root.findall("VariationArchive"):
            rows += parse_record(rec)
    # one row per (variant, significance, trait)
    keys = sorted({r["variation_id"] for r in rows})
    print(f"files={len(files)} VCV records={len(keys)} (variant,RCV) rows={len(rows)}")
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "clinvar_PKLR_rcv_rows.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    # variant-level collapse
    import collections
    per = collections.defaultdict(lambda: collections.Counter())
    for r in rows:
        per[r["variation_id"]][r["significance"]] += 1
    collapse = {}
    for vid, c in per.items():
        s = set(c)
        if s == {"Pathogenic", "Likely pathogenic"} or "Pathogenic" in s or "Likely pathogenic" in s:
            pass
        collapse[vid] = c
    import pickle
    pickle.dump((rows, collapse), open(os.path.join(OUT, "clinvar_rows.pkl"), "wb"))
    print(collections.Counter(r["significance"] for r in rows).most_common())
    print(collections.Counter(r["review_status"] for r in rows).most_common())
    print(collections.Counter(r["trait"] for r in rows).most_common(15))

if __name__ == "__main__":
    main()
