"""Build SYNTHETIC fixtures (not biological data) to unit-test parsers and statistics."""
import pathlib

import numpy as np
from rdkit import Chem

HERE = pathlib.Path(__file__).parent / "fixtures"
HERE.mkdir(exist_ok=True)

# A 12-residue 'target' and a 10-residue 'entity' that is the target with two residues missing
TARGET = "MACKQRSTVWN"          # length 11
ENTITY = "MACKQTVWN"            # 9 residues: target with R,S (positions 6,7) missing
# entity residue i -> target position: 1,2,3,4,5,8,9,10,11

# Synthetic mmCIF: polymer chain A (10 standard residues, one atom each on x = i A) and one ligand
# residue named LIG with two atoms placed within 3 A of residues 2 and 10.
lines = ["data_synthetic", "loop_", "_entity_poly.entity_id", "_entity_poly.pdbx_seq_one_letter_code_can",
         "1", '"MACKQTVWN"', "loop_",
         "_pdbx_poly_seq_scheme.asym_id", "_pdbx_poly_seq_scheme.entity_id", "_pdbx_poly_seq_scheme.seq_id",
         "_pdbx_poly_seq_scheme.mon_id", "_pdbx_poly_seq_scheme.pdb_strand_id", "_pdbx_poly_seq_scheme.auth_seq_num"]
one = {"A": "ALA", "C": "CYS", "M": "MET", "K": "LYS", "Q": "GLN", "T": "THR", "V": "VAL", "W": "TRP", "N": "ASN"}
for i, aa in enumerate(ENTITY, start=1):
    lines += [f"A 1 {i} {one[aa]} A {i}"]
cols = ["group_PDB", "id", "label_atom_id", "label_comp_id", "label_alt_id", "label_asym_id", "auth_asym_id",
        "auth_seq_id", "pdbx_PDB_ins_code", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv",
        "type_symbol", "pdbx_PDB_model_num"]
lines.append("loop_")
lines += [f"_atom_site.{c}" for c in cols]
for i, aa in enumerate(ENTITY, start=1):
    lines.append(f"ATOM {i} CA {one[aa]} . A A {i} ? {i*10.0:.3f} 0.000 0.000 1.00 0.00 C 1")
lines.append(f"HETATM {len(ENTITY)+1} C1 LIG . A A 900 ? 22.000 2.000 0.000 1.00 0.00 C 1")   # near residue 2 (x=20)
lines.append(f"HETATM {len(ENTITY)+2} C2 LIG . A A 900 ? 88.000 2.000 0.000 1.00 0.00 C 1")   # near residue 9 (x=90)
(HERE / "synthetic.cif").write_text("\n".join(lines) + "\n")

# Synthetic SDF for ethanol, to test the local InChIKey computation
m = Chem.MolFromSmiles("CCO")
w = Chem.SDWriter(str(HERE / "ethanol.sdf"))
w.write(m)
w.close()
print("fixtures written to", HERE)
