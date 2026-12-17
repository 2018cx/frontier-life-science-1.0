from geo import *
import json, gemmi, numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from scipy.spatial import cKDTree

RDLogger.DisableLog("rdApp.*")


def saved(url, name):
    f = raw / name
    if not f.exists():
        f.write_bytes(get(url).content)
    return f


forms = [
    "beclomethasone",
    "beclomethasone dipropionate",
    "beclomethasone 17-monopropionate",
    "beclomethasone 21-monopropionate",
    "dexamethasone",
]


def sdf(n):
    f = saved(
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{n}/SDF",
        n.replace(" ", "_") + ".sdf",
    )
    m = Chem.SDMolSupplier(str(f))[0]
    return [
        n,
        m.GetProp("_Name"),
        rdMolDescriptors.CalcMolFormula(m),
        Chem.MolToInchiKey(m),
    ]


df = pd.DataFrame(
    [sdf(n) for n in forms], columns=["compound", "cid", "formula", "key"]
)
print(df.to_string(index=False), flush=True)
df.to_csv(base / "tables/chem.csv", index=False)
for unip in ["P35228", "P04150"]:
    mapping = json.loads(
        saved(
            "https://www.ebi.ac.uk/pdbe/api/mappings/all_isoforms/" + unip,
            unip + ".json",
        ).read_text()
    )[unip]["PDB"]
    print("PDB mappings", unip, len(mapping), flush=True)

    def audit(pid):
        f = saved(
            "https://files.rcsb.org/download/" + pid.upper() + ".cif.gz",
            pid + ".cif.gz",
        )
        block = gemmi.cif.read(str(f)).sole_block()
        rows = []
        ids = {i["struct_asym_id"] for i in mapping[pid]}
        names = {
            r[0]: gemmi.cif.as_string(r[1])
            for r in block.find("_chem_comp.", ["id", "name"])
        }
        types = {
            r[0]: gemmi.cif.as_string(r[1])
            for r in block.find("_chem_comp.", ["id", "formula"])
        }
        at = block.find(
            "_atom_site.",
            [
                "label_asym_id",
                "label_comp_id",
                "label_seq_id",
                "type_symbol",
                "Cartn_x",
                "Cartn_y",
                "Cartn_z",
                "pdbx_PDB_model_num",
            ],
        )
        p = []
        hets = {}
        for a, l, i, e, x, y, z, num in at:
            if num != "1" or e in ["H", "D"] or l == "HOH":
                continue
            if a in ids and i != ".":
                p.append((a, l + i, float(x), float(y), float(z)))
            if i == ".":
                hets.setdefault((a, l), []).append([float(x), float(y), float(z)])
        assert len(p) > 0, (ids, pid)
        tree = cKDTree([v[2:] for v in p])
        for (a, l), xyz in hets.items():
            dist = tree.query(xyz)[0].min()
            res = sorted(
                set(
                    ":".join(p[k][:2])
                    for idxs in tree.query_ball_point(xyz, 4)
                    for k in idxs
                )
            )
            rows.append(
                [
                    pid,
                    unip,
                    ",".join(sorted(ids)),
                    a,
                    l,
                    names[l],
                    types[l],
                    len(xyz),
                    round(dist, 2),
                    len(res),
                    " ".join(res),
                ]
            )
        return rows

    with cf.ThreadPoolExecutor(4) as pool:
        rows = sum(list(pool.map(audit, sorted(mapping))), [])
    tab = pd.DataFrame(
        rows,
        columns=[
            "pdb",
            "uniprot",
            "mapped_asym",
            "asym",
            "comp",
            "name",
            "formula",
            "nHeavy",
            "closest_A",
            "contacts_4A",
            "residues",
        ],
    )
    tab.to_csv(base / "tables" / f"{unip}_contacts.tsv", sep="\t", index=False)
    print(tab.groupby("pdb").comp.unique().map(list).to_string(), flush=True)
    print(
        "unique components",
        tab.comp.nunique(),
        "chlorine-containing, dexamethasone or NOS2 large components:",
    )
    print(
        tab[
            (
                tab.formula.str.contains("Cl", case=False)
                | tab.name.str.contains("dexamethasone", case=False)
                | ((unip == "P35228") & (tab.nHeavy > 6))
            )
        ]
        .sort_values("closest_A")
        .drop_duplicates("comp")[
            ["pdb", "comp", "name", "formula", "closest_A", "contacts_4A"]
        ]
        .to_string(index=False),
        flush=True,
    )
