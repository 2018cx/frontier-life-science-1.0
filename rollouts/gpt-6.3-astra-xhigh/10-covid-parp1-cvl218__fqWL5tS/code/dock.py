from pathlib import Path
import os, subprocess, numpy as np, sys
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

os.chdir(Path(__file__).resolve().parent / "structure")
refs = {"7KK3": "2YQ", "7KK4": "09L", "4ZZZ": "FSU", "5DSY": "UHB"}


def lines(pdb, lig=None):
    return [
        l
        for l in open(pdb + ".pdb")
        if l[0:6].strip() == ("HETATM" if lig else "ATOM")
        and l[21] == "A"
        and l[16] in " A"
        and l[76:78].strip() != "H"
        and (not lig or l[17:20] == lig)
    ]


def xyz(l):
    return np.array([float(l[t : t + 8]) for t in (30, 38, 46)])


def mols():
    base = Chem.MolFromMolFile("cid_71488522_SDF")
    salt = Chem.MolFromMolFile("cid_117734810_SDF")
    iqm = Chem.MolFromMolFile("IQM_ideal.sdf")
    assert (
        Chem.MolToInchiKey(base)
        == Chem.MolToInchiKey(iqm)
        == Chem.MolToInchiKey(
            max(Chem.GetMolFrags(salt, asMols=True), key=lambda x: x.GetNumAtoms())
        )
    )
    smiles = Chem.MolToSmiles(base).replace("CNCc", "C[NH2+]Cc")
    print(
        "identity",
        Chem.MolToInchiKey(base),
        Chem.MolToInchiKey(salt),
        smiles,
        flush=True,
    )
    ligands = {
        "CVLplus": Chem.MolFromSmiles(smiles),
        "CVLneutral": base,
        "ketone": Chem.MolFromSmiles(smiles.replace("C(N)=O", "C(C)=O")),
        "isomer": Chem.MolFromSmiles(
            smiles.replace("cc(F)cc(C(N)=O)", "cc(C(N)=O)cc(F)")
        ),
    }
    for n in ["09L", "2YQ", "FSU"]:
        ligands[n] = Chem.MolFromMolFile(n + "_ideal.sdf")
    return ligands


if __name__ == "__main__":
    for pdb in refs:
        Path(pdb + "A.pdb").write_text("".join(lines(pdb)))
        if not Path(pdb + "A.pdbqt").exists():
            subprocess.run(
                [
                    str(Path.home() / ".local/bin/mk_prepare_receptor.py"),
                    "--read_pdb",
                    pdb + "A.pdb",
                    "-o",
                    pdb + "A",
                    "-p",
                    "--default_altloc",
                    "A",
                    "-x",
                ],
                check=True,
            )
    for n, m in mols().items():
        m = Chem.AddHs(m)
        p = AllChem.ETKDGv3()
        p.randomSeed = 781
        assert AllChem.EmbedMolecule(m, p) == 0
        AllChem.MMFFOptimizeMolecule(m, maxIters=1000)
        Chem.MolToMolFile(m, n + "_start.sdf")
        prep = MoleculePreparation()
        q, ok, err = PDBQTWriterLegacy.write_string(
            prep.prepare(m)[0], add_index_map=True
        )
        assert ok, err
        Path(n + ".pdbqt").write_text(q)
    for seed in [119, 227, 457]:
        for pdb, ref in refs.items():
            center = np.mean([xyz(l) for l in lines(pdb, ref)], axis=0)
            if pdb == "5DSY":
                center = np.mean(
                    [xyz(l) for l in lines(pdb, ref) if int(l[14:16]) <= 16], axis=0
                )
            for lig in ([ref] if pdb != "5DSY" else []) + [
                "CVLplus",
                "CVLneutral",
                "ketone",
                "isomer",
            ]:
                name = f"{pdb}_{lig}_{seed}"
                out = name + ".pdbqt"
                if Path(out).exists() and "ENDMDL" in Path(out).read_text():
                    continue
                cmd = [
                    "../vina",
                    "--receptor",
                    pdb + "A.pdbqt",
                    "--ligand",
                    lig + ".pdbqt",
                    "--cpu",
                    "2",
                    "--exhaustiveness",
                    "4",
                    "--max_evals",
                    "40000",
                    "--num_modes",
                    "9",
                    "--seed",
                    str(seed),
                    "--out",
                    out,
                ]
                for x, t in zip("xyz", center):
                    cmd += ["--center_" + x, str(t), "--size_" + x, "24"]
                with open(name + ".log", "w") as fd:
                    subprocess.run(cmd, stdout=fd, check=True)
                print(name, Path(out).read_text().splitlines()[1], flush=True)
