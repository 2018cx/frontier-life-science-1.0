from coord import *
from Bio.PDB import MMCIFParser
import scipy.stats as st

m = MMCIFParser(QUIET=True).get_structure("8W18", raw / "8W18.cif")[0]
for c, g in [("I", "SERPING1"), ("B", "C1S")]:
    aa = [r for r in m[c] if r.id[0] == " " and r.resname in AA]
    print(
        "8W18",
        c,
        g,
        "residues",
        len(aa),
        "differences",
        [
            (name(r), s[g][r.id[1] - 1])
            for r in aa
            if s[g][r.id[1] - 1] != AA[r.resname]
        ][:8],
    )
for i in [466, 467]:
    c = contacts(
        list(m["I"][i]), [a for a in m["B"].get_atoms() if a.parent.id[0] == " "], 4
    )
    print(
        "C1s contact",
        i,
        len(c),
        [(atomid(x), atomid(y), round(d, 2)) for x, y, d in c[:4]],
    )
reg = json.load(open(raw / "garadacimab.json"))["content"][0]
print(reg["approvalID"], reg["_name"])
m = model("8R8D")
for c, i in zip("HLEI", [0, 2, 0, 2]):
    p = seqres("8R8D", c)
    q = reg["protein"]["subunits"][i]["sequence"]
    print(c, len(p), len(q), "prefix matches", sum(a == b for a, b in zip(p, q)))
for c in "AB":
    p = seqres("8R8D", c)
    q = s["F12"][372:]
    print(
        c,
        len(p),
        "F12 matches starting at 373",
        sum(a == b for a, b in zip(p, q)),
        "differences",
        [(i, a, b) for i, (a, b) in enumerate(zip(p, q), 373) if a != b],
    )
    for h in ["HL", "EI"]:
        ct = contacts(atoms(m, c), atoms(m, h), 4)
        print(
            "8R8D",
            c,
            h,
            len(ct),
            "polar contacts",
            [
                (atomid(x), atomid(y), round(d, 2))
                for x, y, d in ct
                if x.element in "NO" and y.element in "NO"
            ][:4],
        )
p = json.load(open(raw / "NCT04656418.json"))
j = p["protocolSection"]
print(
    "NCT04656418",
    j["identificationModule"]["briefTitle"],
    j["designModule"]["designInfo"],
    j["eligibilityModule"]["eligibilityCriteria"][:340],
)
o = p["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"][0]
print(
    o["title"],
    o["timeFrame"],
    [g["title"] for g in o["groups"]],
    o["denoms"],
    o["paramType"],
    o["dispersionType"],
    o["classes"],
)
(n1, n0) = [int(u["value"]) for u in o["denoms"][0]["counts"]]
(mu1, s1), (mu0, s0) = [
    (float(v["value"]), float(v["spread"]))
    for v in o["classes"][0]["categories"][0]["measurements"]
]
v, w = s1 * s1 / n1, s0 * s0 / n0
df = (v + w) ** 2 / (v * v / (n1 - 1) + w * w / (n0 - 1))
print(
    "ratio",
    mu1 / mu0,
    "difference",
    mu1 - mu0,
    "Welch 95%",
    st.t.interval(0.95, df, loc=mu1 - mu0, scale=np.sqrt(v + w)),
)
# Local geometry checks, using crystal-bound ligands only. Apo H3 preorganization and pose variability.
for p, chs in [("4OGY", "AHL"), ("4OGY", "BMN"), ("4OGX", "AHL")]:
    m, a, b, ct, e = template(p, chs)
    A, H, L = chs
    print(p, chs)
    for c in ["2ANW", "5F8T"]:
        m2 = PDBParser(QUIET=True).get_structure(c, raw / (c + ".pdb"))[0]
        ch = m2["A"]
        r, t, rms, n, pairs = superpose(m[A], model(c)["A"])
        lig = [
            x
            for x in m2.get_atoms()
            if x.parent.resname in ["BEN", "MRZ"] and x.element not in ["H", "D"]
        ]
        dd = cdist(arr(lig) @ r + t, arr(b))
        over = [
            (atomid(lig[i]), atomid(b[j]), round(dd[i, j], 2))
            for i, j in zip(*np.where(dd < 2))
        ]
        print(
            c,
            "native min D189-O to ligand N",
            cdist(
                arr([a for a in ch[189] if a.id.startswith("OD")]),
                arr([x for x in lig if x.element == "N"]),
            )
            .min()
            .round(2),
            "fit",
            n,
            round(rms, 3),
            "ligand hits",
            sum(dd.min(1) < 2),
            "of",
            len(lig),
            "closest",
            sorted(over, key=lambda z: z[2])[:3],
        )
        if c == "2ANW":
            print("catalytic geometry OG-to-NE2; ND1-to-nearest OD, Angstroms")
            for hh, dd, ss in [
                (m[A][434], m[A][483], m[A][578]),
                (ch[57], ch[102], ch[195]),
            ]:
                print(
                    [
                        round(float(ss["OG"] - hh["NE2"]), 3),
                        round(
                            min(float(hh["ND1"] - dd[at]) for at in ["OD1", "OD2"]), 3
                        ),
                    ]
                )
    # closest C of putative scissile backbone to nucleophile
    print(
        "closest Fab carbonyl C to Ser OG",
        min(
            (round(float(m[A][578]["OG"] - u), 3), atomid(u)) for u in b if u.id == "C"
        ),
    )
    # Test displacement of the heavy loop between apo and complex.
    apo = model("4PUB")
    idx = [
        i for i in range(1, 121) if i in m[H] and i in apo["H"] and not (97 <= i <= 111)
    ]

    def alpha(c, idx):
        return arr([c[i]["CA"] for i in idx])

    r, t, rms = fit(alpha(m[H], idx), alpha(apo["H"], idx))
    loop = [i for i in range(97, 112) if i in apo["H"] and i in m[H]]
    print("apo missing", sorted(set(range(97, 112)) - set(loop)))
    delta = alpha(apo["H"], loop) @ r + t - alpha(m[H], loop)
    print(
        "apo H all 1-120 minus loop",
        len(idx),
        round(rms, 3),
        "H3 CA unrefit",
        round(np.sqrt((delta**2).sum() / len(loop)), 3),
        "R106 CA",
        round(np.linalg.norm(delta[loop.index(106)]), 3),
    )
