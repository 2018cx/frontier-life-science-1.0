import sys, json, numpy as np
sys.path.insert(0, "/app/analysis/scripts")
from struct_lib import load_tetramer, protein_residues, ligand_residues, residue_atoms

report = {}
for pdb_id in ["3TCT", "6E6Z", "4HIS"]:
    model = load_tetramer(pdb_id)
    ligs = ligand_residues(model, "3MI")
    prot = protein_residues(model)
    p_atoms = [a for res in prot for a in residue_atoms(res) if a.element != "H"]
    P = np.array([a.get_coord() for a in p_atoms])
    entry = {"n_ligands": len(ligs), "pockets": []}
    for residue in ligs:
        lh = [a for a in residue_atoms(residue, all_altlocs=True) if a.element != "H"]
        L = np.array([a.get_coord() for a in lh])
        d = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
        min_d = d.min(axis=1)
        near = {}
        for atom, dd in zip(p_atoms, min_d):
            if dd <= 4.5:
                key = (atom.parent.parent.id, atom.parent.id[1])
                near.setdefault(key, []).append(float(dd))
        polar = []
        for la in lh:
            if la.element not in ("N", "O"):
                continue
            for pa in p_atoms:
                if pa.element not in ("N", "O"):
                    continue
                dd = float(np.linalg.norm(la.get_coord() - pa.get_coord()))
                if dd <= 3.4:
                    polar.append((round(dd, 2), la.name, la.altloc or "-", pa.parent.parent.id,
                                  pa.parent.id[1], pa.parent.get_resname(), pa.name))
        entry["pockets"].append({
            "lig_chain": residue.parent.id,
            "contact_chains": sorted({k[0] for k in near}),
            "n_residues_4.5A": len(near),
            "residues": sorted({k[1] for k in near}),
            "polar_contacts_3.4A": sorted(polar),
            "centroid": [round(x, 2) for x in L.mean(0)],
            "altlocs": sorted({a.altloc for a in lh} - {""}),
        })
    report[pdb_id] = entry

json.dump(report, open("/app/analysis/results/binding_geometry.json", "w"), indent=1, default=lambda o: float(o))
for pdb_id, e in report.items():
    print("=" * 72)
    print(pdb_id, "tafamidis molecules:", e["n_ligands"])
    for i, pk in enumerate(e["pockets"], 1):
        print(f" pocket{i} (lig chain {pk['lig_chain']}): contact chains {pk['contact_chains']}, "
              f"{pk['n_residues_4.5A']} residues, altlocs={pk['altlocs']}")
        print("  residues <=4.5A:", pk["residues"])
        for c in pk["polar_contacts_3.4A"]:
            print("  polar contact:", c)
