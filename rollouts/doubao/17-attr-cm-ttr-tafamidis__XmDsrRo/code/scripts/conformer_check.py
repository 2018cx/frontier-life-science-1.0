import numpy as np, sys, json
from scipy.optimize import linear_sum_assignment
sys.path.insert(0,"/app/analysis/scripts")
from rdkit import Chem
from rdkit.Chem import AllChem
from struct_lib import load_tetramer, ligand_residues, residue_atoms

chebi = json.load(open("/app/analysis/results/chem_identity.json"))
mol = Chem.AddHs(Chem.MolFromSmiles(chebi["chebi_smiles"]))
cids = AllChem.EmbedMultipleConfs(mol, numConfs=30, randomSeed=42, maxAttempts=300)
props = AllChem.MMFFGetMoleculeProperties(mol)
energies = []
for cid in cids:
    ff = AllChem.MMFFGetMoleculeForceField(mol, props, confId=cid)
    ff.Minimize(); energies.append((ff.CalcEnergy(), cid))
energies.sort()
best = energies[0][1]
heavy_idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
P0 = np.array([mol.GetConformer(best).GetAtomPosition(i) for i in heavy_idx])
P_elem = [mol.GetAtomWithIdx(i).GetSymbol() for i in heavy_idx]

m6 = load_tetramer("6E6Z")
lig = [r for r in ligand_residues(m6, "3MI") if r.parent.id == "A"][0]
atoms = [a for a in residue_atoms(lig) if a.element != "H"]
Q = np.array([a.get_coord() for a in atoms]); Q_elem = [a.element.title() for a in atoms]
assert sorted(P_elem) == sorted(Q_elem)

# element-constrained assignment of crystal atoms to SMILES-mol atoms
cost = np.full((len(P0), len(Q)), 1e6)
for i, e in enumerate(P_elem):
    for j, e2 in enumerate(Q_elem):
        if e == e2:
            cost[i, j] = np.linalg.norm(P0[i] - Q[j])
ri, ci = linear_sum_assignment(cost)
Qm = Q[ci]
pc, qc = P0.mean(0), Qm.mean(0)
U, S, Vt = np.linalg.svd((P0-pc).T @ (Qm-qc))
D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))]); R = Vt.T @ D @ U.T
rmsd = float(np.sqrt(np.mean((((P0-pc)@R.T) - (Qm-qc))**2)))
out = {"n_embedded_conformers": len(cids),
       "mmff_energy_range_kcal_mol": [round(energies[0][0],2), round(energies[-1][0],2)],
       "crystal_vs_lowest_energy_independent_conformer_RMSD_A": round(rmsd,3)}
json.dump(out, open("/app/analysis/results/conformer_check.json","w"), indent=1)
print(json.dumps(out, indent=1))
