from dock import *
from rdkit.Chem import rdMolAlign, rdMolTransforms
from scipy.spatial.distance import cdist
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.warning")
import pandas as pd


def crystal(p, lig, ch):
    m = Chem.MolFromMolFile(lig + "_ideal.sdf")
    b = "".join(
        l
        for l in open(p + ".pdb")
        if l.startswith("HETATM")
        and l[21] == ch
        and l[17:20] == lig
        and l[16] in " A"
        and l[76:78].strip() != "H"
    )
    q = Chem.MolFromPDBBlock(b, sanitize=False)
    q = AllChem.AssignBondOrdersFromTemplate(m, q)
    idx = q.GetSubstructMatch(m)
    return Chem.RenumberAtoms(q, list(idx))


# Map the benzene, fused heterocycle, carboxamide and para phenyl; two N substitutions.
iqm = [8, 9, 10, 11, 12, 13, 14, 15, 16, 19, 20, 21, 7, 4, 3, 2, 5, 6]
jd = [12, 13, 16, 17, 18, 19, 20, 21, 15, 23, 22, 14, 11, 8, 7, 6, 9, 10]
rows = []
for chain in "ABCD":
    ref = crystal("7KK5", "3JD", chain)
    rec = {
        (int(l[22:26]), l[12:16].strip()): xyz(l)
        for l in open("7KK5.pdb")
        if l.startswith("ATOM")
        and l[21] == chain
        and l[16] in " A"
        and l[76:78].strip() != "H"
    }
    prot = np.array(list(rec.values()))
    for alt in "ABC":
        m = crystal("8TNB", "IQM", alt)
        maps = [list(zip(iqm, jd)), list(zip(iqm, jd[:13] + [10, 9, 6, 7, 8]))]
        rms, transform, match = rdMolAlign.GetBestAlignmentTransform(m, ref, map=maps)
        from rdkit.Chem import rdMolTransforms

        rdMolTransforms.TransformConformer(m.GetConformer(), transform)
        co = m.GetConformer().GetPositions()
        dist = lambda i, k: np.linalg.norm(co[i] - rec[k])
        D = cdist(co, prot)
        a, b = np.unravel_index(np.argmin(D), D.shape)
        row = dict(
            receptor=chain,
            conformer=alt,
            rms=rms,
            OGly=dist(20, (863, "N")),
            NGly=dist(19, (863, "O")),
            OSer=dist(20, (904, "OG")),
            min_dist=D.min(),
            min_core=D[iqm].min(),
            clashes=(D < 2.2).sum(),
            closest=str((int(a), list(rec)[b])),
            dihedral=rdMolTransforms.GetDihedralDeg(m.GetConformer(), 16, 14, 15, 20),
        )
        rows.append(row)
        Chem.MolToMolFile(m, "over_" + chain + alt + ".sdf")
x = pd.DataFrame(rows)
x.to_csv("../results/overlay.tsv", sep="\t", index=False)
print(
    "matched",
    len(iqm),
    [
        i
        for i, j in zip(iqm, jd)
        if m.GetAtomWithIdx(i).GetSymbol() != ref.GetAtomWithIdx(j).GetSymbol()
    ],
)
print(x.round(3).to_string(index=False))
print(x.select_dtypes("number").agg(["min", "median", "max"]).round(3).to_string())
