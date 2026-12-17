from pathlib import Path
import os, pandas as pd, numpy as np, gemmi as g
from scipy.spatial.distance import cdist

os.chdir("/app/analysis")
seq = lambda f: "".join(Path("raw/" + f + ".fasta").read_text().splitlines()[1:])
bub = seq("BUB1")
mad = seq("Q9Y6D9")
print("BUB1 and MAD1 segment contacts <=4A")
for code in ["7b1f", "7b1h", "7b1j"]:
    b = g.cif.read("raw/" + code + ".cif").sole_block()
    s = g.make_structure_from_block(b)
    s.merge_chain_parts()
    refs = b.get_mmcif_category("_struct_ref_seq.")
    ids = dict(zip(refs["pdbx_strand_id"], refs["pdbx_db_accession"]))
    print(code, b.find_value("_refine.ls_d_res_high"), ids)

    def atoms(ch):
        return [
            (c.name, r.seqid.num, r.name, a.name, list(a.pos))
            for c in ch
            for r in c.get_polymer()
            for a in r
            if not a.is_hydrogen() and a.altloc in ("\x00", "A")
        ]

    partner = atoms([c for c in s[0] if ids[c.name] == "Q9Y6D9"])
    for c in s[0]:
        if ids[c.name] != "O43683":
            continue
        pep = atoms([c])
        d = cdist([a[-1] for a in pep], [a[-1] for a in partner])
        pairs = {
            (pep[i][1], partner[j][0], partner[j][1]) for i, j in zip(*np.where(d <= 4))
        }
        pThr = [
            (round(d[i, j], 3), pep[i][3], partner[j][:4])
            for i, j in zip(*np.where(d <= 3.5))
            if pep[i][2] == "TPO"
            and "P" in pep[i][3]
            and pep[i][3].startswith("O")
            and partner[j][3].startswith("N")
        ]
        print(
            c.name,
            "pairs",
            len(pairs),
            "BUB1 residues",
            len(set(p[0] for p in pairs)),
            "phosphothreonine contacts",
            sorted(pThr)[:3],
        )
for bait in ["BUB1B", "BUB3"]:
    d = pd.read_table("raw/" + bait + "_proteinGroups.txt", low_memory=False)
    good = ~(
        d[["Reverse", "Potential contaminant", "Only identified by site"]] == "+"
    ).any(axis=1)
    d = d[good & (d["Unique peptides"] >= 2)]
    d = d[
        d["Gene names"].isin(["BUB1", "BUB1B", "BUB3", "MAD2L1", "CDC20", "GAPDH"])
    ].set_index("Gene names")
    print(bait, d["Unique peptides"].to_dict())
    Y = d.filter(regex="^Intensity ").groupby(level=0).sum().T
    Y.index = Y.index.str.replace("Intensity ", "")
    Y.to_csv(bait + "_IP.tsv", sep="\t")
    groups = Y.index.str.rsplit("_", n=1).str[0]
    med = Y.groupby(groups).median()
    print("median intensities\n", med.to_string())
    rel = Y.div(Y[bait], axis=0).groupby(groups).median()
    if bait == "BUB3":
        print(
            "median Venus-BUB3 / Venus intensity ratios",
            (med.loc["Venus-BUB3"] / med.loc["Venus"]).round(2).to_dict(),
        )
        print("BUB1 intensities\n", Y["BUB1"].to_string())
    else:
        for cell in ["HELA", "HAP1", "RPE1"]:
            for label in ["KO", "KOsiRNA"] if cell == "HELA" else ["KO"]:
                print(
                    "median bait-normalized ratio vs WT",
                    cell,
                    label,
                    (rel.loc[cell + "_" + label] / rel.loc[cell + "_WT"])
                    .round(5)
                    .to_dict(),
                )
    P = pd.read_table("raw/" + bait + "_peptides.txt", low_memory=False)
    b = P[
        (P["Leading razor protein"] == "O43683")
        & (P["Unique (Groups)"] == "yes")
        & P.Sequence.map(lambda x: x in bub)
    ]
    T = b.set_index("Sequence").filter(regex="^Intensity ").T
    T.index = T.index.str.replace("Intensity ", "")
    print(
        "n BUB1 group-unique peptides matching O43683",
        len(b),
        "detected per run",
        (T > 0).sum(1).to_dict(),
    )
    T.to_csv(bait + "_BUB1_peptides.tsv", sep="\t")
