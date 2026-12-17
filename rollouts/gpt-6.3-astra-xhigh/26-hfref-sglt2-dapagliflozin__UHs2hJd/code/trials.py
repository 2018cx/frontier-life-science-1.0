from fetch import raw
import scipy.stats as st, numpy as np, json
from structure import checklig, Chem


def trial(t):
    j = json.load(open(raw / ("nctfull.json" if t == "03036124" else f"NCT{t}.json")))
    p = j["protocolSection"]
    print(
        "NCT" + t, p["conditionsModule"]["conditions"], p["designModule"]["designInfo"]
    )
    print(
        [
            k
            for k in p["eligibilityModule"]["eligibilityCriteria"].splitlines()
            if "lvef" in k.lower()
        ][:1]
    )
    results = j["resultsSection"]
    for m in results["baselineCharacteristicsModule"]["measures"]:
        if m["title"] == "LVEF":
            print("baseline", m["title"], m["classes"])
    return results["outcomeMeasuresModule"]["outcomeMeasures"]


def values(o):
    g = [a["id"] for a in o["groups"]]
    n = {a["groupId"]: int(a["value"]) for a in o["denoms"][0]["counts"]}
    a = {r["groupId"]: r for r in o["classes"][0]["categories"][0]["measurements"]}
    print(
        o["title"],
        o["unitOfMeasure"],
        o["timeFrame"],
        o["paramType"],
        o.get("dispersionType", ""),
        [(s["title"], n[s["id"]], a[s["id"]]["value"]) for s in o["groups"]],
    )
    return [
        np.array([float(a[k].get(f, np.nan)) for k in g]) for f in ("value", "spread")
    ] + [np.array([n[k] for k in g])]


def diff(o, i, j):
    y, s, n = values(o)
    assert o["dispersionType"] == "Standard Deviation"
    v = s**2 / n
    t = v[i] + v[j]
    df = t**2 / (v[i] ** 2 / (n[i] - 1) + v[j] ** 2 / (n[j] - 1))
    d = y[i] - y[j]
    print(
        "SD",
        s,
        "difference/95 Welch",
        round(d, 4),
        (d + np.array([-1, 1]) * st.t.ppf(0.975, df) * np.sqrt(t)).round(3),
    )


z = np.array([-1.96, 1.96])
d = trial("03036124")
for k in [0, 1, 4, 5]:
    events, _, N = values(d[k])
    risks = events / N
    rd = risks[0] - risks[1]
    logrr = np.log(risks[0] / risks[1])
    se = (1 / events - 1 / N).sum() ** 0.5
    print(
        "risks",
        risks,
        "RD",
        rd,
        "95CI",
        rd + z * np.sqrt(sum(risks * (1 - risks) / N)),
        "RR",
        np.exp(logrr),
        "95CI",
        np.exp(logrr + z * se),
        "Fisher P",
        st.fisher_exact([events, N - events]).pvalue,
    )
d = trial("02582840")
diff(d[9], 2, 0)
diff(d[9], 1, 0)
d = trial("04730947")
for k in [0, 1, 3, 4]:
    diff(d[k], 0, 1)
for m in [Chem.SDMolSupplier(str(raw / "empa.sdf"))[0], checklig("7R3", "7vsi")]:
    print("empa/7R3", Chem.MolToSmiles(m), Chem.MolToInchiKey(m))
d = trial("03057977")
y, s, n = values(d[0])
print("empagliflozin/placebo IRR", y[1] / y[0])
print(d[0]["classes"])
