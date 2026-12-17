from get import *
import gemmi
from rdkit import Chem
from rdkit.Chem import (
    rdMolDescriptors as D,
    rdChemReactions,
    Descriptors,
    rdFingerprintGenerator as F,
)
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers
from rdkit import DataStructs
import pandas as pd

ba, coa = Chem.SDMolSupplier(str(R / "pair.sdf"))
rx = rdChemReactions.ReactionFromSmarts("[C:1](=[O:2])[OH].[SH:3]>>[C:1](=[O:2])[S:3]")
prod = rx.RunReactants([ba, coa])
active = prod[0][0]
Chem.SanitizeMol(active)


def ccd(i):
    b = gemmi.cif.read_file(str(R / (i + ".cif"))).sole_block()
    sm = next(
        r[2].strip('"')
        for r in b.find(
            "_pdbx_chem_comp_descriptor.", ["type", "program", "descriptor"]
        )
        if r[0] == "SMILES_CANONICAL" and r[1] == "CACTVS"
    )
    return Chem.MolFromSmiles(sm)


w = ccd("W1K")
fp = F.GetMorganGenerator(radius=2, fpSize=2048)
tan = lambda a, b: DataStructs.TanimotoSimilarity(
    fp.GetFingerprint(a), fp.GetFingerprint(b)
)
if __name__ == "__main__":
    for p in prod:
        Chem.SanitizeMol(p[0])
    print(
        "acid ends",
        len(prod),
        "unique products",
        len(set(Chem.MolToSmiles(p[0]) for p in prod)),
        "unassigned chiral centers",
        Chem.FindMolChiralCenters(active, includeUnassigned=True),
    )
    print("PC ba", Chem.MolToSmiles(ba), Chem.MolToInchiKey(ba))
    print("PC CoA", Chem.MolToSmiles(coa), Chem.MolToInchiKey(coa))
    print("hypothesis", Chem.MolToSmiles(active))
    print("W1K", Chem.MolToSmiles(w))
    with Chem.SDWriter(str(O / "hypotheses.sdf")) as writer:
        # Vary only the new alcohol-bearing carbon, not phosphate representations
        (center,) = [
            i
            for i, t in Chem.FindMolChiralCenters(active, includeUnassigned=True)
            if t == "?" and active.GetAtomWithIdx(i).GetSymbol() == "C"
        ]
        for i, flag in enumerate(
            [Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW]
        ):
            p = Chem.Mol(active)
            p.GetAtomWithIdx(center).SetChiralTag(flag)
            p.SetProp("_Name", "Proposed BA-CoA " + str(i))
            writer.write(p)
            print("isomer", i, Chem.MolToSmiles(p))
    for name, m in [
        ("BA", ba),
        ("CoA", coa),
        ("BA-CoA", active),
        ("W1K", w),
        ("ACO", ccd("ACO")),
        ("Q5B", ccd("Q5B")),
    ]:
        print(
            name,
            D.CalcMolFormula(m),
            "Da",
            round(Descriptors.ExactMolWt(m), 5),
            "HA",
            m.GetNumHeavyAtoms(),
            "TPSA",
            round(D.CalcTPSA(m), 2),
            "rot",
            D.CalcNumRotatableBonds(m),
            "aromatic rings",
            D.CalcNumAromaticRings(m),
            "thioesters",
            len(m.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[SX2]"))),
            "Tanimoto vs modeled",
            round(tan(m, active), 3),
            "has whole CoA heavy graph",
            m.HasSubstructMatch(coa),
        )

    def cut(m):
        c, o, s = m.GetSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[SX2]"))
        m = Chem.RWMol(m)
        m.RemoveBond(c, s)
        m.GetAtomWithIdx(c).SetNumExplicitHs(1)
        return next(
            k
            for k in Chem.GetMolFrags(m, asMols=True)
            if not k.HasSubstructMatch(Chem.MolFromSmarts("[S]"))
        )

    print(
        "W1K vs modeled after thioester cleavage (acyl aldehydes)",
        tan(cut(active), cut(w)),
        Chem.MolToSmiles(cut(w)),
    )
    pdbs = json.load(open(R / "pdbe.json"))["P53396"]
    rows = []
    for pid in sorted(set(x["pdb_id"] for x in pdbs)):
        b = gemmi.cif.read_file(str(R / (pid + ".cif.gz"))).sole_block()
        s = gemmi.make_structure_from_block(b)
        formula = {
            r[0]: r[1].strip("\"'").replace(" ", "")
            for r in b.find("_chem_comp.", ["id", "formula"])
        }
        for c in s[0]:
            for r in c:
                if r.het_flag != "H" or r.name == "HOH":
                    continue
                z = {a.name: a.element.name for a in r if a.element.name != "H"}
                rows.append(
                    [
                        pid,
                        c.name,
                        r.seqid.num,
                        r.name,
                        formula[r.name],
                        len(z),
                        sum(e == "C" for e in z.values()),
                        sum(e == "S" for e in z.values()),
                    ]
                )
    a = pd.DataFrame(
        rows, columns="pdb chain id ligand formula HA carbons sulfurs".split()
    )
    a.to_csv(O / "ligands.tsv", sep="\t", index=False)
    print(
        "entries",
        len(set(x["pdb_id"] for x in pdbs)),
        "instances",
        len(a),
        "ligands",
        a.ligand.nunique(),
    )
    print(
        a.groupby(["ligand", "formula"])
        .agg(
            {"pdb": "nunique", "HA": ["min", "max"], "carbons": "max", "sulfurs": "max"}
        )
        .to_string()
    )
