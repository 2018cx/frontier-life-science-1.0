from fetch import raw
import json, collections, pandas as pd, numpy as np, scipy.stats as st
from pathlib import Path

T = Path("/app/analysis/tables")
coords = {}
for g, k in zip(
    ["SLC5A2", "SLC5A1", "TTN", "BAG3"], ["s2ensembl", "s1ensembl", "ttn", "bag3"]
):
    a = json.load(open(raw / (k + ".json")))
    coords[g] = (a["start"], a["end"])
    print(g, a["assembly_name"], a["seq_region_name"], coords[g])
res = []
for f in sorted(raw.glob("GCST*.*.tsv")):
    study, g, _ = f.name.split(".")
    x = pd.read_table(f)
    a, b = coords[g]
    assert (
        x.p_value.between(0, 1).all()
        and x.standard_error.gt(0).all()
        and x.variant_id.is_unique
    )
    for r in [0, 100000, 500000] if g == "SLC5A2" else [0, 100000]:
        m = x[x.base_pair_location.between(a - r, b + r)]
        if m.empty:
            continue
        z = m.loc[m.p_value.idxmin()]
        res.append(
            [
                study,
                g,
                r,
                len(m),
                z.rsid,
                z.base_pair_location,
                z.p_value,
                0.05 / len(m),
                m.n.min(),
                m.n.max(),
            ]
        )
df = pd.DataFrame(
    res,
    columns=[
        "study",
        "gene",
        "radius",
        "tested",
        "lead",
        "position",
        "minP",
        "Bonf",
        "minN",
        "maxN",
    ],
)
print(df.to_string(index=False))
df.to_csv(T / "region.tsv", sep="\t", index=False)
x = pd.read_table(raw / "GCST90654628.SLC5A2.tsv")
a, b = coords["SLC5A2"]
print("HFrEF main: body+lead-eQTL")
q = pd.read_table(raw / "ciseqtl.tsv")
q = q[q.position.between(a - 500000, b + 500000)].copy()
print("eQTL rows", len(q))
q = q.drop_duplicates(["variant", "beta", "se", "pvalue"])
assert q.variant.is_unique
for r in x[x.base_pair_location.between(a, b) | x.rsid.eq("rs11863026")].itertuples():
    print(
        r.rsid,
        r.base_pair_location,
        r.effect_allele,
        r.other_allele,
        "freq",
        r.effect_allele_frequency,
        "beta/se/p",
        r.beta,
        r.standard_error,
        r.p_value,
        "CI",
        r.beta + np.array([-1, 1]) * 1.96 * r.standard_error,
        "80% min beta at 5e-8",
        (st.norm.isf(2.5e-8) + st.norm.ppf(0.8)) * r.standard_error,
    )
    print(
        "in exon?",
        any(
            e["start"] <= r.base_pair_location <= e["end"]
            for t in json.load(open(raw / "s2gene.json"))["Transcript"]
            if t["is_canonical"]
            for e in t["Exon"]
        ),
    )
    d = json.load(
        open(
            raw / (("dyn" + r.rsid if r.rsid != "rs11863026" else "leadDyn") + ".json")
        )
    )
    assert d["variantId"] == "chr" + r.variant_id + "_b38"
    v = st.linregress(d["genotypes"], d["data"])
    print(
        "GTExV10 n, carriers, simple slope/p, portal NES/error/p/t²",
        len(d["data"]),
        d["hetCount"] + d["homoAltCount"],
        v.slope,
        v.pvalue,
        d["nes"],
        d["error"],
        d["pValue"],
        d["tStatistic"] ** 2,
    )
print(
    "kidney QTD000261",
    len(q),
    q.pvalue.min(),
    0.05 / len(q),
    q.loc[q.pvalue.idxmin(), ["variant", "rsid", "beta", "se", "an"]].to_dict(),
)
# GWAS IDs ref/alt; check and align exact alleles, avoid ambiguous strand variants for sensitivity analysis
x["variant"] = "chr" + x.variant_id
z = x.merge(q, on="variant", validate="1:1")
print("shared", len(z))
z = z[(z.effect_allele == z.alt) & (z.other_allele == z.ref)]
z = z[(z.type == "SNP") & ~(z.ref + z.alt).isin(["AT", "TA", "CG", "GC"])]
print(
    "shared nonpalindromic SNV exact alt",
    len(z),
    "minp eqtl/hf",
    z.pvalue.min(),
    z.p_value.min(),
)
print(
    z.nsmallest(3, "pvalue")[
        [
            "variant",
            "rsid_x",
            "beta_x",
            "standard_error",
            "p_value",
            "beta_y",
            "se",
            "pvalue",
        ]
    ]
)
z.to_csv(T / "harmonized.tsv", index=False, sep="\t")
# single-causal-variant coloc model: standard Wakefield ABFs (prior SD 0.15 expression, 0.2 disease), enumerate hypotheses
for sd1, sd2 in [(0.15, 0.2), (0.1, 0.05), (0.25, 0.10)]:

    def abf(y, se, sd):
        r = sd**2 / (sd**2 + se**2)
        return np.sqrt(1 - r) * np.exp(0.5 * r * (y / se) ** 2)

    A = abf(z.beta_y, z.se, sd1)
    B = abf(z.beta_x, z.standard_error, sd2)
    both = (A * B).sum()
    for prior in [1e-6, 1e-5, 1e-4]:
        v = np.array(
            [
                1,
                1e-4 * A.sum(),
                1e-4 * B.sum(),
                1e-8 * (A.sum() * B.sum() - both),
                prior * both,
            ]
        )
        print("SDeQTL,SDGWAS,p12; PP H0-4", sd1, sd2, prior, (v / v.sum()).round(7))
# ClinVar: unique single gene variants and submitted traits, not people
hits = []
for f in raw.glob("cv[0-9]*.json"):
    for k, d in json.load(open(f))["result"].items():
        if k == "uids" or len(d["genes"]) != 1 or d["genes"][0]["symbol"] != "SLC5A2":
            continue
        germ = d["germline_classification"]
        ts = [e["trait_name"] for e in germ["trait_set"]]
        cs = d["molecular_consequence_list"]
        lof = bool(
            set(cs)
            & {
                "frameshift variant",
                "nonsense",
                "splice acceptor variant",
                "splice donor variant",
            }
        )
        plp = germ["description"] in (
            "Pathogenic",
            "Likely pathogenic",
            "Pathogenic/Likely pathogenic",
        )
        hits.append(
            [
                d["accession"],
                d["title"],
                lof,
                plp,
                "Familial renal glucosuria" in ts,
                ";".join(ts),
                germ["review_status"],
            ]
        )
y = pd.DataFrame(
    hits, columns=["id", "title", "pLoF", "PLP", "FRG", "traits", "review"]
)
assert y.id.is_unique
y.to_csv(T / "clinvar.tsv", sep="\t", index=False)
print(
    "ClinVar sole gene n, traits",
    len(y),
    collections.Counter(k for t in y.traits for k in t.split(";")),
)
print(y.groupby(["FRG", "pLoF", "PLP"]).size())
print(y.query("pLoF and FRG and PLP").review.value_counts())
print(y.query("pLoF and FRG and PLP").head(5).to_string(index=False))
print(
    y[y.title.str.contains("Asn654|Asn101|Gln457|Ser287|Lys321")]
    .iloc[:8, :6]
    .to_string(index=False)
)
