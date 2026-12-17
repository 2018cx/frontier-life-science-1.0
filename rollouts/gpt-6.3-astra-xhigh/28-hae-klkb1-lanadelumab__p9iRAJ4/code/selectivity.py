from coord import *
from collections import Counter

m, a, b, ct, epi = template()
common = epi & template("4OGX")[4] & template("4OGY", "BMN")[4]
ext = template(cut=5)[4]
triad = {434, 483, 578, 572}
dom = set(range(391, 627))
burial = {int(k): v for k, v in json.load(open(out / "buried.json")).items()}
print("site and pocket", [(i, s["KLKB1"][i - 1]) for i in sorted(triad)])
for g in [
    "KLKB1",
    "F11",
    "F12",
    "F9",
    "F10",
    "F2",
    "F7",
    "KLK1",
    "PLG",
    "PRSS1",
    "PLAT",
    "PLAU",
    "C1S",
    "PROC",
]:
    d = next(
        f
        for f in proteins[g]["features"]
        if f["type"] == "Domain" and f["description"] == "Peptidase S1"
    )["location"]
    lo, hi = [d[k]["value"] for k in ["start", "end"]]
    q = s[g][lo - 1 : hi]
    maps = {i + 391: j + lo for i, j in match(s["KLKB1"][390:626], q).items()}
    ident = {i for i, j in maps.items() if s["KLKB1"][i - 1] == s[g][j - 1]}
    print(
        g,
        proteins[g]["primaryAccession"],
        lo,
        hi,
        "triad+Asp189",
        "".join(s[g][maps[i] - 1] if i in maps else "-" for i in sorted(triad)),
        "domain/all4A/core/5A/other",
        *[f"{len(x & ident)}/{len(x)}" for x in [dom, epi, common, ext, dom - epi]],
        "weighted4 %.2f%%"
        % (100 * sum(burial[i] for i in epi & ident) / sum(burial[i] for i in epi)),
    )
    if g in ["F11", "F12", "KLK1", "F10", "PLG"]:
        print(
            " differences",
            " ".join(
                s["KLKB1"][i - 1]
                + str(i)
                + "/"
                + (s[g][maps[i] - 1] + str(maps[i]) if i in maps else "-")
                for i in sorted(epi - ident)
            ),
        )
print(
    "KLKB1 buried residues",
    [
        (name(m["A"][i]), round(burial[i], 1))
        for i in sorted(epi, key=lambda x: -burial[x])
    ],
)
# Use sequence aligned, outlier-trimmed superposition, plus alignment by the local active-site backbone as a sensitivity check.
panel = {
    "KLKB1": "4OGY:A 4OGX:A 4OGY:B 2ANW:A 2ANY:A 5F8T:A 6T7P:A 6O1G:A",
    "F11": "1ZHM:A 1ZHR:A 1XX9:A 1XX9:B",
    "F12": "6B74:B 6B77:B",
    "F2": "1PPB:H",
    "F7": "1DAN:H",
    "F9": "1RFN:A",
    "F10": "1HCG:A 1FJS:A",
    "KLK1": "1SPJ:A 8YGY:A",
    "PLG": "1BML:A",
    "PRSS1": "1TRN:A",
    "PLAT": "1A5H:A",
}


# Count mobile residues that hit Fab with any heavy atom / backbone, and geometrical matches for observed polar contacts.
def test(p, ch, g):
    mob = model(p)[ch]
    r, t, rms, n, matchmap = superpose(m["A"], mob)
    matched = {k.id[1]: v for k, v in matchmap.items()}
    # local fit uses triad and Asp189 alpha carbon plus backbone N, C, O
    loc = sorted(triad)
    r2, t2, rms2 = fit(
        *[
            arr([chain[i][at] for i in loc for at in ["CA", "N", "C", "O"]])
            for chain in [m["A"], matched]
        ]
    )
    atoms2 = list(mob.get_atoms())
    results = []
    for rot, trans in [(r, t), (r2, t2)]:
        coords = arr(atoms2) @ rot + trans
        ds, js = cKDTree(arr(b)).query(coords)
        hits = [atoms2[i] for i in np.where(ds < 2)[0]]
        clashes = {a.parent for a in hits}
        bbclashes = {a.parent for a in hits if a.id in ("N", "CA", "C", "O")}
        aaa = [u for u in atoms2 if u.element == "O"]
        tree = cKDTree(arr(aaa) @ rot + trans)
        mind = min(
            tree.query(u.coord)[0] for u in m["H"][106] if u.id in ["NH1", "NH2"]
        )
        results.append((len(clashes), len(bbclashes), round(mind, 2)))
    print(
        g,
        p,
        ch,
        "fit",
        n,
        round(rms, 2),
        "local",
        round(rms2, 2),
        "anchors",
        ",".join([name(matched[i]) for i in loc]),
        "global/local (all,bb,R106-O)",
        *results,
    )
    if g == "F11" or g == "KLKB1":
        trip = []
        for i in [437, 479, 483, 527, 554, 572, 575, 600, 604]:
            if i not in matched:
                continue
            v = matched[i]
            trip.append(f"{name(m['A'][i])}/{name(v)}")
        print(" polar sites", " ".join(trip))


for g, pp in panel.items():
    for pid in pp.split():
        test(*pid.split(":"), g)
