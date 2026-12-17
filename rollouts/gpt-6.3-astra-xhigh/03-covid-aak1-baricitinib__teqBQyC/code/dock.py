from pathlib import Path
import os, subprocess as sp, re, sys, itertools, concurrent.futures as cf
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from Bio.PDB import PDBParser
from meeko import MoleculePreparation, PDBQTWriterLegacy

os.chdir(Path(__file__).resolve().parent)
Path("dock").mkdir(exist_ok=True)
ALL = {
    "5L4Q": "LKB",
    "4WSQ": "KSA",
    "5TE0": "XIN",
    "8GMC": "YFV",
    "8GMD": "ZRR",
    "9QB5": "F7I",
}


def protein(p, l):
    lines = Path(f"raw/{p}.pdb").read_text().splitlines()
    a = [
        s[:16] + " " + s[17:]
        for s in lines
        if s.startswith("ATOM  ")
        and s[21] == "A"
        and s[16] in " A"
        and s[76:78].strip() != "H"
    ]
    Path(f"dock/{p}.pdb").write_text("\n".join(a) + "\nEND\n")
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile

    os.environ["OPENMM_CPU_THREADS"] = "1"
    f = PDBFixer(filename=f"dock/{p}.pdb")
    f.findMissingResidues()
    f.missingResidues = {}
    f.findMissingAtoms()
    f.addMissingAtoms(seed=103)
    with open(f"dock/{p}_built.pdb", "w") as o:
        PDBFile.writeFile(f.topology, f.positions, o, keepIds=True)
    res = sp.run(
        [
            str(Path.home() / ".local/bin/mk_prepare_receptor.py"),
            "--read_pdb",
            f"dock/{p}_built.pdb",
            "-o",
            f"dock/{p}",
            "-p",
            "-a",
        ],
        capture_output=True,
        text=True,
    )
    Path(f"logs/{p}.prep").write_text(res.stdout + res.stderr)
    res.check_returncode()
    coords = [
        list(map(float, s[30:54].split()))
        for s in lines
        if s.startswith("HETATM")
        and s[21] == "A"
        and s[17:20] == l
        and s[16] in " A"
        and s[76:78].strip() != "H"
    ]
    return np.mean(coords, axis=0)


def prep(lig):
    m = Chem.AddHs(Chem.MolFromMolFile(f"raw/{lig}.sdf"))
    m.RemoveAllConformers()
    par = AllChem.ETKDGv3()
    par.randomSeed = 4628
    assert AllChem.EmbedMolecule(m, par) == 0
    AllChem.MMFFOptimizeMolecule(m, maxIters=1000)
    Chem.MolToMolFile(m, "dock/" + lig + ".mol")
    setup = MoleculePreparation().prepare(m)[0]
    s, ok, msg = PDBQTWriterLegacy.write_string(setup, add_index_map=True)
    assert ok, msg
    Path("dock/" + lig + ".pdbqt").write_text(s)


def run(arg):
    p, l, seed, center = arg
    nm = f"{p}_{l}_{seed}"
    op = Path("dock/" + nm + ".pdbqt")
    if op.exists() and "ENDMDL" in op.read_text():
        return
    args = [
        "./vina_arm",
        "--receptor",
        f"dock/{p}.pdbqt",
        "--ligand",
        f"dock/{l}.pdbqt",
        "--cpu",
        "1",
        "--seed",
        str(seed),
        "--exhaustiveness",
        "10",
        "--num_modes",
        "8",
        "--out",
        str(op),
    ]
    for axis, x in zip("xyz", center):
        args.extend(["--center_" + axis, f"{x:.3f}", "--size_" + axis, "24"])
    with open(f"logs/{nm}.log", "w") as w:
        cp = sp.run(args, stdout=w, stderr=sp.STDOUT)
    print(nm, cp.returncode, flush=True)


if __name__ == "__main__":
    targets = ["5L4Q", "4WSQ", "5TE0"]
    jobs = []
    prep("baricitinib")
    for p in targets:
        l = ALL[p]
        prep(l)
        center = protein(p, l)
        print(p, l, center, flush=True)
        for seed in [221, 547, 819]:
            for mol in [l, "baricitinib"]:
                jobs.append((p, mol, seed, center))
    with cf.ThreadPoolExecutor(2) as pool:
        list(pool.map(run, jobs))
