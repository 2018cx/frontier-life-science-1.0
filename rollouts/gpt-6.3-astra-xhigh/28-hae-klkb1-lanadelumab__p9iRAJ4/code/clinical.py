"""Work only with outcome arm data, not registry analyses or conclusions."""

from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
import json, re, math, scipy.stats as st

folder = Path(__file__).resolve().parent
raw = folder / "raw"
load = lambda f: json.loads((raw / f).read_text())
drug = load("donidalorsen.json")["content"][0]
probe = Seq(drug["nucleicAcid"]["subunits"][0]["sequence"]).reverse_complement()
print(drug["_name"], drug["approvalID"], "length", len(probe))
for r in SeqIO.parse(raw / "mrna.fa", "fasta"):
    gene = re.findall(r"\((\w+)\)", r.description)[0]
    if (
        gene
        not in "KLKB1 F11 F12 F10 F2 F7 F9 PLG SERPING1 PRSS1 PLAT KNG1 PROC".split()
    ):
        continue
    d, i = min(
        (sum(a != b for a, b in zip(probe, r.seq[i : i + len(probe)])), i + 1)
        for i in range(len(r) - len(probe) + 1)
    )
    print(
        gene,
        r.id,
        "min mismatch count",
        d,
        "start",
        i,
        "stop",
        i + len(probe) - 1,
        "exact hits",
        r.seq.count_overlap(probe),
    )


def fetch(n):
    j = load("NCT" + n + ".json")
    p = j["protocolSection"]
    design = p["designModule"]["designInfo"]
    print(
        "\nNCT" + n,
        p["identificationModule"]["briefTitle"],
        design["allocation"],
        design["maskingInfo"],
    )
    print(
        "population:",
        [
            line[:205]
            for line in p["eligibilityModule"]["eligibilityCriteria"].splitlines()
            if any(
                z in line.lower()
                for z in [
                    "diagnosis of hae",
                    "diagnosis of hereditary",
                    "normal c1-inh angioedema",
                ]
            )
        ][:2],
    )
    return j["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]


def rows(o, j=0):
    c = o["classes"][j]
    ns = {
        z["groupId"]: int(z["value"]) for z in c.get("denoms", o["denoms"])[0]["counts"]
    }
    ms = {z["groupId"]: z for z in c["categories"][0]["measurements"]}
    return [(g["title"], ns[g["id"]], ms[g["id"]]) for g in o["groups"]]


def means(o, j=0):
    print(
        o["title"], o["classes"][j].get("title", ""), o["paramType"], o["unitOfMeasure"]
    )
    v = [(a, n, float(m["value"]), float(m["spread"])) for a, n, m in rows(o, j)[:2]]
    print(v)
    (_, n0, x0, s0), (_, n1, x1, s1) = v
    a, b = s0 * s0 / n0, s1 * s1 / n1
    df = (a + b) ** 2 / (a * a / (n0 - 1) + b * b / (n1 - 1))
    diff = x1 - x0
    h = st.t.ppf(0.975, df) * math.sqrt(a + b)
    print(
        "mean ratio %.4f difference %.4f Welch 95%% CI [%.4f, %.4f], df %.2f"
        % (x1 / x0, diff, diff - h, diff + h, df)
    )


def adjusted(o):
    print(
        o["title"],
        o["timeFrame"],
        o["paramType"],
        o["dispersionType"],
        o["unitOfMeasure"],
    )
    ref = float(rows(o)[0][2]["value"])
    for a, n, m in rows(o):
        v = float(m["value"])
        print(
            a,
            n,
            v,
            m["lowerLimit"],
            m["upperLimit"],
            "ratio %.4f reduction %.2f%%" % (v / ref, 100 * (1 - v / ref)),
        )


o = fetch("04030598")
means(o[0])
for k in [6, 5]:
    for j in range(2):
        means(o[k], j)
o = fetch("05139810")
adjusted(o[0])
print([g["description"][:150] for g in o[0]["groups"]])
print(o[2]["title"])
for i, (a, n, m) in enumerate(rows(o[2])):
    possibilities = [
        k for k in range(n + 1) if abs(100 * k / n - float(m["value"])) < 0.05
    ]
    print(a, possibilities, n, m["value"])
    (k,) = possibilities
    if i == 0:
        k0, n0 = k, n
        continue
    p = st.fisher_exact([[k, n - k], [k0, n0 - k0]]).pvalue
    print(
        "risk difference",
        k / n - k0 / n0,
        "two-sided Fisher",
        p,
        "Bonferroni",
        min(2 * p, 1),
    )
o = fetch("02586805")
adjusted(o[0])
adjusted(o[2])
o = fetch("04206605")
means(o[0])
for j in [0, -1]:
    means(o[14], j)
o = fetch("04070326")
print(o[20]["title"], o[20]["unitOfMeasure"])
for j in [0, -1]:
    print(o[20]["classes"][j]["title"], rows(o[20], j))
