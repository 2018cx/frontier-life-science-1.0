import sys, numpy as np
sys.path.insert(0, "/app/analysis/scripts")
from struct_lib import load_tetramer, protein_residues, ligand_residues, residue_atoms

for pdb_id in ["3TCT", "6E6Z", "4HIS"]:
    model = load_tetramer(pdb_id)
    p_atoms = [a for r in protein_residues(model) for a in r.get_atoms() if a.element in ("N", "O")]
    print("=" * 70, pdb_id)
    for residue in ligand_residues(model, "3MI")[:2]:
        print(f" ligand on chain {residue.parent.id}")
        groups = {}
        for a in residue_atoms(residue, all_altlocs=True):
            if a.element in ("N", "O"):
                groups.setdefault(a.altloc or "-", []).append(a)
        for alt, atoms in sorted(groups.items()):
            for la in atoms:
                hits = []
                for pa in p_atoms:
                    dd = float(np.linalg.norm(la.get_coord() - pa.get_coord()))
                    if dd <= 3.6:
                        hits.append((round(dd, 2), f"{pa.parent.parent.id}{pa.parent.id[1]}{pa.parent.get_resname()}.{pa.name}"))
                if hits:
                    print(f"  altloc {alt} {la.name}: {sorted(hits)}")
