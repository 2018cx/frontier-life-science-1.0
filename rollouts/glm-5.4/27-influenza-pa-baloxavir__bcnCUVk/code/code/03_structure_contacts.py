"""Step 3: link 2 - direct measurement of baloxavir-acid contacts in PA endonuclease structures.

Ligands in every mmCIF are identified from the chem_comp SMILES block (RDKit Morgan Tanimoto
to the PubChem baloxavir-acid SMILES). Protein atom contacts < 4.5 A and metal-ion distances
< 3.0 A are computed from the coordinates.
"""
import glob, json
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs
from Bio.PDB import MMCIFParser


def fp(smiles):
    m = Chem.MolFromSmiles(smiles)
    return AllChem.GetMorganFingerprintAsBitVect(m, 2, 1024) if m else None


if __name__ == "__main__":
    props = json.load(open("/app/data/raw/baloxavir_acid_props.json"))["PropertyTable"]["Properties"][0]
    ref = fp(props["IsomericSMILES"])
    out = open("/app/analysis/tables/pa_ligand_contacts.csv", "w")
    out.write("pdb,chain,resnum,resname,atom,lig_atom,dist_A\n")
    summ = open("/app/analysis/tables/pa_ligand_summary.csv", "w")
    summ.write("pdb,lig_chem_comp,tanimoto_to_baloxavir_acid,n_contacts\n")
    for f in sorted(glob.glob("/app/data/raw/*.cif")):
        pdb = f.split("/")[-1][:-4]
        best, best_t = None, 0.0
        for line in open(f):
            if line.startswith("chem_comp_smiles"):
                t = DataStructs.TanimotoSimilarity(ref, fp(line.split()[4].strip("'\"")))
                if t > best_t:
                    best, best_t = line.split()[1], t
        if best is None or best_t < 0.9:
            summ.write(f"{pdb},none,{best_t:.3f},0\n")
            continue
        model = MMCIFParser(QUIET=True).get_structure(pdb, f)[0]
        lig = [a for a in model.get_atoms() if a.get_parent().get_resname().strip() == best]
        met = [a for a in model.get_atoms() if a.element in ("MN", "MG")]
        prot = [a for a in model.get_atoms() if a.get_parent().get_id()[0] == " "]
        n = 0
        for a in lig:
            for p in prot:
                d = np.linalg.norm(a.coord - p.coord)
                if d < 4.5:
                    n += 1
                    r = p.get_parent()
                    out.write(f"{pdb},{r.get_parent().id},{r.get_id()[1]},{r.get_resname()},{p.get_name()},{a.get_name()},{d:.2f}\n")
            for m in met:
                d = np.linalg.norm(a.coord - m.coord)
                if d < 3.0:
                    out.write(f"{pdb},,{m.get_parent().get_id()[1]},{m.get_parent().get_resname()},{m.get_name()},{a.get_name()},{d:.2f}\n")
        summ.write(f"{pdb},{best},{best_t:.3f},{n}\n")
        print(pdb, best, round(best_t, 3), n, "contacts")
