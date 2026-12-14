from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
smiles = {"rentosertib": "CC(C)n1cnc(c2ccc(F)cc2)c1c3[nH]cc(n3)C(=O)Nc4ccc(cc4)N5CCN(C)CC5"}
for name, smi in smiles.items():
    m = Chem.MolFromSmiles(smi)
    m = Chem.AddHs(m)
    params = AllChem.ETKDGv3(); params.useRandomCoords = True; params.randomSeed = 42
    rc = AllChem.EmbedMolecule(m, params=params)
    val = AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
    Chem.MolToMolFile(m, f"dock/{name}.sdf")
    print(name, "heavy", m.GetNumHeavyAtoms(), "MW", round(Descriptors.MolWt(m),1), "embed", rc, "mmff", val)
