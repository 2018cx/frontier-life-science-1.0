"""Crystallographic interfaces, control peptide and identity checks. All residue indices are author numbers."""

from coord import *

reg = json.load(open(raw / "abseq3.txt"))["content"][0]
chains = reg["protein"]["subunits"]
print(reg["_name"], reg["approvalID"])
for pdb in ["4OGX", "4OGY", "4PUB"]:
    print(
        pdb,
        [
            l.strip()
            for l in (raw / (pdb + ".pdb")).read_text().splitlines()
            if l.startswith(
                (
                    "REMARK   2 RESOLUTION",
                    "REMARK   3   FREE R VALUE                     :",
                )
            )
        ],
    )
    for chain in "HLMN" if pdb == "4OGY" else "HL":
        q = chains[0 if chain in "HM" else 2]["sequence"]
        z = seqres(pdb, chain)
        print(
            chain,
            "matched",
            sum(a == b for a, b in zip(z, q)),
            "/",
            len(z),
            "registered length",
            len(q),
        )
        assert z == q[: len(z)]
for p, ch, partner, off in [
    ("7QOX", "AB", "CD", 18),
    ("7QOT", "AB", "CD", 18),
    ("7F2O", "R", "D", 0),
]:
    m = model(p)
    for pp in partner:
        for a in ch:
            c = contacts(atoms(m, a), atoms(m, pp), 4)
            rs = sorted({y.parent.id[1] + off for x, y, d in c})
            print(
                p,
                a,
                pp,
                "atom pairs",
                len(c),
                "receptor residues",
                len({x.parent for x, y, d in c}),
                "peptide",
                seq(m[pp]),
                "contact sites",
                rs,
            )
            if off:
                assert all(
                    AA[y.parent.resname] == s["KNG1"][y.parent.id[1] + off - 1]
                    for x, y, d in c
                )
            else:
                assert seq(m[pp]) == s["KNG1"][380:389]
for p in ["4OGX", "4OGY"]:
    m = model(p)
    for c in "A" if p == "4OGX" else "AB":
        ss = seqres(p, c)
        wt = s["KLKB1"][390:631]
        print(
            p,
            c,
            "KLKB1 SEQRES 391-631 match",
            sum(x == y for x, y in zip(wt, ss)),
            len(ss),
            "substitutions",
            [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(wt, ss), 391) if x != y],
        )
        print("coordinates", len(m[c]), list(m[c])[0], list(m[c])[-1])
        assert all(AA[r.resname] == ss[r.id[1] - 391] for r in m[c])
        for h, l in ["HL"] if p == "4OGX" else ["HL", "MN"]:
            print(
                "chain check", c + h + l, len(contacts(atoms(m, c), atoms(m, h + l), 4))
            )
for c in "HL":
    z = seqres("4OGY", c)
    print("sequence", c, z[:125])
cons = []
par = []
summ = []
atfile = open(out / "interface.tsv", "w")
print("PDB\tchains\tKLKB1\tFab\tdistance_A", file=atfile)
for p, chs in [("4OGY", "AHL"), ("4OGY", "BMN"), ("4OGX", "AHL")]:
    m, a, b, ct, epi = template(p, chs)
    ag, h, l = chs
    print("\n", p, chs)
    ct5 = contacts(a, b, 5)
    for x, y, d in ct5:
        print(p, chs, atomid(x), atomid(y), "%.4f" % d, sep="\t", file=atfile)
    for lim in [3.5, 4, 5]:
        q = [(x.parent, y.parent) for x, y, d in ct5 if d <= lim]
        print(
            "cutoff",
            lim,
            "atom pairs, residue pairs, epitope, heavy, light",
            len(q),
            len(set(q)),
            len(set(x for x, y in q)),
            *[len({y for x, y in q if y.parent.id == ch}) for ch in [h, l]],
        )
    pr = {("H" if y.parent.parent.id == h else "L", y.parent.id[1]) for x, y, d in ct}
    par.append(pr)
    cons.append(epi)
    print("epitope", " ".join(name(m[ag][i]) for i in sorted(epi)))
    print(
        "paratope",
        " ".join(c + "." + name(m[h if c == "H" else l][i]) for c, i in sorted(pr)),
    )
    for key, aset in [
        (
            "H3 Cys96-Trp112 interior",
            [x for x in b if x.parent.parent.id == h and 97 <= x.parent.id[1] <= 111],
        ),
        ("H", atoms(m, h)),
        ("L", atoms(m, l)),
    ]:
        print(key, "atom pairs <=4A", len(contacts(a, aset, 4)))
    for i in [396, 453, 494, 503, 434, 483, 578, 572]:
        x, y, d = contacts(list(m[ag][i]), b, 60)[0]
        print("nearest", atomid(x), atomid(y), "%.3f" % d)
    for i, j in [
        (572, 106),
        (483, 105),
        (578, 106),
        (578, 105),
        (434, 105),
        (434, 106),
    ]:
        c = contacts(
            [a for a in m[ag][i] if a.id not in ["N", "C", "O", "CA"]],
            [a for a in m[h][j] if a.id not in ["N", "C", "O", "CA"]],
            12,
        )
        print("sidechain", [(atomid(x), atomid(y), round(d, 3)) for x, y, d in c[:2]])
    vc = ET.fromstring(gzip.open(raw / (p + "_validation.xml.gz")).read())
    vc = {
        (n.get("chain"), int(n.get("resnum"))): float(n.get("rscc"))
        for n in vc.findall("ModelledSubgroup")
        if n.get("rscc") and n.get("icode") == " "
    }
    print(
        "wwPDB density RSCC",
        [
            (ch, i, vc.get((ch, i)))
            for ch, i in [(ag, 572), (ag, 578), (h, 105), (h, 106)]
        ],
    )
    for points in [600, 1200] if chs == "AHL" and p == "4OGY" else [600]:
        separate = {**sasa(m, ag, points), **sasa(m, h + l, points)}
        bound = sasa(m, chs, points)
        areas = {
            cid: sum(separate[k] - v for k, v in bound.items() if k[0] == cid)
            for cid in chs
        }
        print(
            "SASA",
            points,
            "isolated minus bound",
            areas,
            "half-sum",
            sum(areas.values()) / 2,
        )
        print(
            "H3 burial",
            round(sum(separate[(h, i)] - bound[(h, i)] for i in range(97, 112)), 2),
        )
        if p == "4OGY" and ag == "A":
            json.dump(
                {i: separate[c, i] - v for (c, i), v in bound.items() if c == ag},
                open(out / "buried.json", "w"),
            )
    # use KLKB1 fold as anchor, transform the independently observed bound peptide
    ref = model("5F8T")
    r, t, rms, n, pairs = superpose(m[ag], ref["A"])
    print(
        "5F8T fit",
        n,
        "RMSD",
        rms,
        "triad and pocket",
        [(name(m[ag][i]), name(pairs[m[ag][i]])) for i in [434, 483, 578, 572]],
    )
    pep = atoms(ref, "P")
    pp = arr(pep) @ r + t
    dd = cdist(pp, arr(b))
    print(
        "peptide",
        seq(ref["P"]),
        "clashes <2A peptide atoms",
        int((dd.min(1) < 2).sum()),
        "/",
        len(pep),
        "pairs",
        int((dd < 2).sum()),
        "residues",
        sorted({name(pep[j].parent) for j in np.where(dd.min(1) < 2)[0]}),
    )
    print(
        "KLKB1-to-peptide contacts",
        [
            (name(rr), round(cdist(arr(list(rr)), pp).min(), 3))
            for rr in [m[ag][572], m[ag][578]]
        ],
    )
    for i in range(1, 11):
        pa = [a for a in pep if a.parent.id[1] == i]
        d = cdist(arr(pa) @ r + t, arr(b))
        i1, i2 = np.unravel_index(np.argmin(d), d.shape)
        print("overlay", atomid(pa[i1]), atomid(b[i2]), round(d.min(), 3))
    print(
        "R106/R4 guanidinium CZ distance",
        np.linalg.norm(ref["P"][4]["CZ"].coord @ r + t - m[h][106]["CZ"].coord),
    )
    print(
        "steric control peptide overlaps <2A with Fab outside heavy loop",
        int(
            (
                dd[
                    :,
                    [
                        i
                        for i, a in enumerate(b)
                        if not (a.parent.parent.id == h and 97 <= a.parent.id[1] <= 111)
                    ],
                ]
                < 2
            ).sum()
        ),
    )
    print(
        "OG to neighboring amide C/N",
        [
            (
                i,
                round(m[ag][578]["OG"] - m[h][i]["C"], 3),
                round(m[ag][578]["OG"] - m[h][i + 1]["N"], 3),
            )
            for i in [104, 105, 106]
        ],
    )
atfile.close()
common = set.intersection(*cons)
print("core", len(common), " ".join(name(m["A"][i]) for i in sorted(common)))
print("common Fab", sorted(set.intersection(*par)))
print("union", len(set.union(*cons)))
print("Jaccard AHL X/Y", len(cons[0] & cons[2]) / len(cons[0] | cons[2]))
