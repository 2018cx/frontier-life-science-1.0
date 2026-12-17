from pathlib import Path
import gzip, xml.etree.ElementTree as ET, re, json
import pandas as pd
from collections import Counter

base = Path(__file__).resolve().parent
raw = base / "raw"
out = base / "results"
rows = []
seen = set()
dup = []
for file in sorted(raw.glob("vcv*.xml.gz")):
    for v in ET.fromstring(gzip.open(file).read()):
        vid = v.get("VariationID")
        assert vid not in seen
        seen.add(vid)
        genes = sorted(
            set(
                n.get("Symbol")
                for n in v.findall("./ClassifiedRecord/SimpleAllele/GeneList/Gene")
            )
        )
        for r in v.findall("./ClassifiedRecord/RCVList/RCVAccession"):
            t = [
                c.text or ""
                for c in r.findall("./ClassifiedConditionList/ClassifiedCondition")
            ]
            c = r.find("./RCVClassifications/GermlineClassification")
            if c is None:
                continue
            name = "|".join(t).lower()
            has = (
                "hereditary angioedema" in name
                or "angioedema, hereditary" in name
                or "hereditary c1 esterase inhibitor deficiency" in name
            )
            label = c.findtext("Description", "")
            review = c.findtext("ReviewStatus", "")
            pos = label in [
                "Pathogenic",
                "Likely pathogenic",
                "Pathogenic/Likely pathogenic",
            ]
            rows.append(
                dict(
                    id=vid,
                    gene=",".join(genes),
                    trait=name,
                    ntraits=len(t),
                    title=v.get("VariationName"),
                    rcv=r.get("Accession"),
                    label=label,
                    review=review,
                    hae=has,
                    defic="prekallikrein deficiency" in name,
                    plp=pos,
                    criteria=review.startswith("criteria provided")
                    or "expert panel" in review
                    or "practice guideline" in review,
                    multi="multiple submitters, no conflicts" in review
                    or "expert panel" in review
                    or "practice guideline" in review,
                )
            )
x = pd.DataFrame(rows)
x.to_csv(out / "conditions.tsv", sep="\t", index=False)
print(len(seen), "VCVs", len(x), "RCVs")
print("HAE traits", x[x.hae].trait.value_counts().to_dict())
print(
    "record counts include any multi-trait matching RCV",
    x[x.hae & (x.ntraits > 1)].shape[0],
)
print(
    "single-gene only. columns: unique variations, P/LP, criteria P/LP, multi+ P/LP, named fs/Ter in P/LP"
)
for gene in "SERPING1 F12 KNG1 PLG KLKB1 F11 F2 F7 F9 F10 ANGPT1 MYOF HS3ST6 CPN1 KLKB1_def".split():
    y = x[
        (x.gene == gene.split("_")[0])
        & (x.defic if "_" in gene else x.hae)
        & (x.ntraits == 1)
    ]
    z = y[y.plp]
    print(
        gene,
        y.id.nunique(),
        z.id.nunique(),
        z[z.criteria].id.nunique(),
        z[z.multi].id.nunique(),
        z[z.title.str.contains(r"\(p\.[A-Z][a-z]{2}\d+(?:fs|Ter)\)")].id.nunique(),
    )
    if gene in ["F12", "KNG1", "PLG", "SERPING1", "KLKB1_def"]:
        print(
            z[
                z.title.str.contains(
                    "Arg466|Lys330|Thr328|Met379|Pro574|Trp402|Gln536|Arg113"
                )
            ][["id", "title", "rcv", "label", "review"]].to_string(index=False)
        )
print(
    "positives in excluded multigene/other genes",
    x[
        x.hae
        & x.plp
        & ~x.gene.isin(
            "SERPING1 F12 KNG1 PLG KLKB1 F11 F2 F7 F9 F10 ANGPT1 MYOF HS3ST6 CPN1".split()
        )
    ]
    .gene.value_counts()
    .to_dict(),
)
for g, locs in dict(
    SERPING1=[466],
    KNG1=[379, 380, 389],
    F12=[328, 372],
    KLKB1=[390],
    F11=[387],
    F10=[234],
    F2=[363],
    PLG=[330, 580],
).items():
    j = json.loads(next(raw.glob("uniprot_" + g + "_*.json")).read_text())
    s = j["sequence"]["value"]
    print(
        g, j["primaryAccession"], [(l, s[l - 5 : l] + "|" + s[l : l + 5]) for l in locs]
    )
    for f in j["features"]:
        a, b = (f["location"][k].get("value") for k in ["start", "end"])
        if f["type"] in ["Chain", "Peptide", "Site", "Glycosylation"] and (
            a in locs or b in locs or a - 1 in locs
        ):
            print(
                " ",
                f["type"],
                f["description"],
                a,
                b,
                s[a - 1 : b] if b - a < 16 else "",
            )
