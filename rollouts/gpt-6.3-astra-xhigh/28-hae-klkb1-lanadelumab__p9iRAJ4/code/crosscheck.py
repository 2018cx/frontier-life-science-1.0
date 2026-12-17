from coord import *
from collections import Counter, defaultdict
import pandas as pd

# Affected-sample check without using disease classifications to count variants.
hae = lambda t: any(
    w in t.lower()
    for w in (
        "hereditary angioedema",
        "angioedema, hereditary",
        "hereditary c1 esterase inhibitor deficiency",
    )
)
allcv = [v for f in raw.glob("vcv*.xml.gz") for v in ET.fromstring(gzip.open(f).read())]
tbl = []
matched = defaultdict(set)
for v in allcv:
    g = sorted(
        set(
            c.get("Symbol")
            for c in v.findall("./ClassifiedRecord/SimpleAllele/GeneList/Gene")
        )
    )
    if len(g) != 1:
        continue
    for c in v.findall(".//ClinicalAssertion"):
        tt = [
            n.text or ""
            for n in c.findall("TraitSet/Trait/Name/ElementValue")
            if n.get("Type") == "Preferred"
        ]
        if len(tt) != 1 or not hae(tt[0]):
            continue
        statuses = [
            sample.findtext("AffectedStatus")
            for sample in c.findall("ObservedInList/ObservedIn/Sample")
            if sample.findtext("Origin") in ["germline", "inherited"]
        ]
        if "yes" not in statuses:
            continue
        row = c.find("ClinVarAccession")
        tbl.append(
            [
                g[0],
                v.get("VariationID"),
                v.get("VariationName"),
                row.get("Accession"),
                row.get("OrgID"),
                tt[0],
            ]
        )
        matched[g[0]].add(v.get("VariationID"))
frame = pd.DataFrame(tbl, columns=["gene", "id", "name", "SCV", "org", "trait"])
frame.to_csv(out / "affected.tsv", sep="\t", index=False)
print("Named single HAE phenotype, germline/inherited and marked affected. Unique IDs")
print({k: len(v) for k, v in matched.items()})
print(
    frame[frame.name.str.contains("Arg466|Thr328|Lys330|Met379")].to_string(index=False)
)
print(
    "SERPING1 examples",
    frame[(frame.gene == "SERPING1") & frame.name.str.contains("fs|Ter")]
    .head(3)
    .to_string(index=False),
)
# Protein inhibitor in catalytic pose as a positive control.
fx = model("1XX9")
print(
    "1XX9 native",
    [
        (atomid(x), atomid(y), round(d, 2))
        for x, y, d in contacts(list(fx["A"][189]), list(fx["C"][84]), 3.2)
    ],
)
print("native O-gamma to P1 carbonyl C", fx["A"][195]["OG"] - fx["C"][84]["C"])
for p, chs in [("4OGY", "AHL"), ("4OGY", "BMN"), ("4OGX", "AHL")]:
    m, a, b, ct, epi = template(p, chs)
    A, H, L = chs
    r, t, rms, n, mp = superpose(m[A], fx["A"])
    print(p, chs, "fit", n, "rms", round(rms, 3))
    print(
        "overlaid FXIa inhibitor R84, R106 CZ separation",
        np.linalg.norm(fx["C"][84]["CZ"].coord @ r + t - m[H][106]["CZ"].coord),
        "OG to fitted R84 carbonyl",
        np.linalg.norm(fx["C"][84]["C"].coord @ r + t - m[A][578]["OG"].coord),
        "OG to R106 carbonyl",
        m[A][578]["OG"] - m[H][106]["C"],
    )
    print(
        "P1 backbone direction cosine N-to-C",
        round(
            float(
                np.dot(
                    (fx["C"][84]["C"].coord - fx["C"][84]["N"].coord) @ r,
                    (m[H][106]["C"].coord - m[H][106]["N"].coord),
                )
                / (
                    np.linalg.norm(fx["C"][84]["C"].coord - fx["C"][84]["N"].coord)
                    * np.linalg.norm(m[H][106]["C"].coord - m[H][106]["N"].coord)
                )
            ),
            3,
        ),
    )
    for i in [527, 554, 604]:
        print(
            "specificity",
            name(m[A][i]),
            [
                (atomid(x), atomid(y), round(d, 2))
                for x, y, d in ct
                if x.parent.id[1] == i
                and x.id not in ["C", "N", "O", "CA"]
                and x.element in "NO"
                and y.element in "NO"
                and d < 3.5
            ][:3],
        )
