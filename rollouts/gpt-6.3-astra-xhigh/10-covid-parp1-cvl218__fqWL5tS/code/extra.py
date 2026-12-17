from dock import *

pdb = "7KK5"
ref = "3JD"
Path(pdb + "A.pdb").write_text("".join(lines(pdb)))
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
m = Chem.MolFromMolFile("3JD_ideal.sdf")
n = next(
    a
    for a in m.GetAtoms()
    if a.GetSymbol() == "N" and a.GetTotalNumHs() == 1 and not a.GetIsAromatic()
)
n.SetFormalCharge(1)
n.SetNumExplicitHs(2)
Chem.SanitizeMol(m)
print(Chem.MolToSmiles(m))
m = Chem.AddHs(m)
p = AllChem.ETKDGv3()
p.randomSeed = 781
assert AllChem.EmbedMolecule(m, p) == 0
AllChem.MMFFOptimizeMolecule(m, maxIters=1000)
Chem.MolToMolFile(m, "3JD_start.sdf")
q, ok, err = PDBQTWriterLegacy.write_string(
    MoleculePreparation().prepare(m)[0], add_index_map=True
)
assert ok, err
Path("3JD.pdbqt").write_text(q)
center = np.mean([xyz(l) for l in lines(pdb, ref)], axis=0)
for seed in [119, 227, 457]:
    for lig in ["3JD", "CVLplus", "CVLneutral", "ketone", "isomer"]:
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
            "120000",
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
