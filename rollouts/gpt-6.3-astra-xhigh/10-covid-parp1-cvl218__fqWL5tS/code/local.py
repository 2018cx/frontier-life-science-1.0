from dock import *
from rdkit import RDLogger
import pandas as pd
from scipy.spatial.distance import cdist

RDLogger.DisableLog("rdApp.warning")
rec = {(int(l[22:26]), l[12:16].strip()): xyz(l) for l in lines("7KK5")}
native = np.array([xyz(l) for l in lines("7KK5", "3JD")])
center = native.mean(0)
rows = []
for i in ["A", "B", "C", "native"]:
    if i != "native":
        m = Chem.MolFromMolFile("over_A" + i + ".sdf")
        n = m.GetAtomWithIdx(18)
        o = 20
        nh = 19
    else:
        m = Chem.MolFromMolFile("3JD_ideal.sdf")
        m = AllChem.AssignBondOrdersFromTemplate(
            m, Chem.MolFromPDBBlock("".join(lines("7KK5", "3JD")), sanitize=False)
        )
        n = m.GetAtomWithIdx(3)
        o = 22
        nh = 23
    assert (
        n.GetSymbol() == "N"
        and n.GetTotalNumHs() == 1
        and m.GetAtomWithIdx(o).GetSymbol() == "O"
        and m.GetAtomWithIdx(nh).GetSymbol() == "N"
    )
    n.SetFormalCharge(1)
    n.SetNumExplicitHs(2)
    Chem.SanitizeMol(m)
    k = m.GetNumAtoms()
    start = m.GetConformer().GetPositions()
    m = Chem.AddHs(m, addCoords=True)
    q, ok, err = PDBQTWriterLegacy.write_string(
        MoleculePreparation().prepare(m)[0], add_index_map=True
    )
    assert ok, err
    name = "fit_" + i
    Path(name + ".pdbqt").write_text(q)
    cmd = [
        "../vina",
        "--receptor",
        "7KK5A.pdbqt",
        "--ligand",
        name + ".pdbqt",
        "--cpu",
        "1",
        "--seed",
        "119",
        "--out",
        name + "_min.pdbqt",
        "--local_only",
    ]
    for j, t in zip("xyz", center):
        cmd += ["--center_" + j, str(t), "--size_" + j, "24"]
    r = subprocess.run(cmd, capture_output=True, text=True, check=True)
    Path(name + ".log").write_text(r.stdout)
    log = [l for l in r.stdout.splitlines() if "Estimated Free Energy" in l]
    print(i, log)
    ls = Path(name + "_min.pdbqt").read_text().splitlines()
    at = {int(l[6:11]): xyz(l) for l in ls if l.startswith("ATOM")}
    mp = [int(t) for l in ls if l.startswith("REMARK INDEX MAP") for t in l.split()[3:]]
    mp = dict(zip(mp[::2], mp[1::2]))
    co = np.array([at[mp[j + 1]] for j in range(k)])
    mov = np.sqrt(np.mean(((co - start) ** 2).sum(axis=1)))
    mind = cdist(co, np.array(list(rec.values()))).min()
    d = lambda a, b: np.linalg.norm(a - b)
    rows.append(
        dict(
            i=i,
            rms=mov,
            minD=mind,
            O_Gly=d(co[o], rec[863, "N"]),
            N_Gly=d(co[nh], rec[863, "O"]),
            O_Ser=d(co[o], rec[904, "OG"]),
        )
    )
x = pd.DataFrame(rows)
print(x.round(3).to_string(index=False))
x.to_csv("../results/local.tsv", sep="\t", index=False)
