import sys, numpy as np
sys.path.insert(0, "/app/analysis/scripts")
from struct_lib import load_tetramer, protein_residues, ligand_residues, residue_atoms

for pdb_id in ["3TCT", "6E6Z", "4HIS"]:
    model = load_tetramer(pdb_id)
    p_pol = [a for r in protein_residues(model) for a in r.get_atoms() if a.element in ("N", "O")]
    p_all = [a for r in protein_residues(model) for a in r.get_atoms() if a.element != "H"]
    print("=" * 72, pdb_id)
    for residue in ligand_residues(model, "3MI")[:2]:
        print(f" ligand chain {residue.parent.id}")
        seen = set()
        for la in residue_atoms(residue, all_altlocs=True):
            if la.element not in ("N", "O"):
                continue
            key = (la.name, la.altloc)
            dpol = sorted((float(np.linalg.norm(la.get_coord() - pa.get_coord())),
                           f"{pa.parent.parent.id}{pa.parent.id[1]}{pa.parent.get_resname()}.{pa.name}")
                          for pa in p_pol)[:3]
            dall = sorted((float(np.linalg.norm(la.get_coord() - pa.get_coord())),
                           f"{pa.parent.parent.id}{pa.parent.id[1]}{pa.parent.get_resname()}.{pa.name}")
                          for pa in p_all)[:2]
            print(f"  {la.name}(alt {la.altloc or '-'}): nearest polar {dpol} | nearest any {dall}")
