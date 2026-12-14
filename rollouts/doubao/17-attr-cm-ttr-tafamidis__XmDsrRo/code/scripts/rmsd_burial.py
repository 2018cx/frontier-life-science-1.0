import sys, json, numpy as np
sys.path.insert(0, "/app/analysis/scripts")
from struct_lib import load_tetramer, protein_residues, ligand_residues, residue_atoms
from Bio.PDB.Superimposer import Superimposer
from Bio.PDB.SASA import ShrakeRupley

def ca_map(model):
    return {r.id[1]: r["CA"] for ch in model.get_chains() if ch.id == "A" for r in protein_residues(ch)}

ref = load_tetramer("1TTA")
ref_ca = ca_map(ref)
rows = []
for pdb_id in ["3TCT", "6E6Z", "4HIS", "1TTR"]:
    m = load_tetramer(pdb_id)
    ca = ca_map(m)
    common = sorted(set(ref_ca) & set(ca))
    sup = Superimposer()
    sup.set_atoms([ref_ca[p] for p in common], [ca[p] for p in common])
    sup.apply([m[ch] for ch in "ABCD" if ch in [c.id for c in m.get_chains()]])
    global_rmsd = sup.rms
    pocket = [13, 15, 17, 54, 106, 108, 109, 110, 117, 118, 119]
    pk = np.sqrt(np.mean([(ref_ca[p].get_coord() - ca[p].get_coord())**2 for p in common if p in pocket]))
    r122 = float(np.linalg.norm(ref_ca[122].get_coord() - ca[122].get_coord())) if 122 in common else None
    rows.append({"structure": pdb_id, "global_CA_RMSD_A": round(global_rmsd, 3),
                 "pocket_CA_RMSD_A": round(float(pk), 3), "res122_CA_displacement_A": r122})

# ligand burial: tafamidis SASA free vs in complex (6E6Z, single conformer)
out = {"rmsd_vs_apo_1TTA": rows}
for pdb_id in ["6E6Z", "3TCT"]:
    m = load_tetramer(pdb_id)
    lig = [r for r in ligand_residues(m, "3MI") if r.parent.id == "A"][0]
    # free ligand SASA: isolate
    sr = ShrakeRupley(n_points=500)
    sr.compute(m, level="A")
    complex_sasa = sum(a.sasa for a in lig.get_atoms() if a.element != "H")
    # build a standalone copy: compute on ligand only by zeroing others is messy;
    # instead estimate free SASA via separate structure containing only ligand atoms
    from Bio.PDB.Structure import Structure
    from Bio.PDB.Model import Model
    from Bio.PDB.Chain import Chain
    import copy
    s2 = Structure("lig"); md = Model(0); ch = Chain("L")
    r2 = copy.deepcopy(lig)
    ch.add(r2); md.add(ch); s2.add(md)
    sr2 = ShrakeRupley(n_points=500); sr2.compute(s2, level="A")
    free_sasa = sum(a.sasa for a in s2.get_atoms() if a.element != "H" and hasattr(a, "sasa"))
    out[pdb_id] = {"ligand_complex_SASA_A2": round(complex_sasa, 1),
                   "ligand_free_SASA_A2": round(free_sasa, 1),
                   "buried_fraction": round(1 - complex_sasa / free_sasa, 3)}
json.dump(out, open("/app/analysis/results/rmsd_burial.json", "w"), indent=1)
print(json.dumps(out, indent=1))
