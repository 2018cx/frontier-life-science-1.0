import json
import numpy as np
from Bio.PDB import PDBParser

p = PDBParser(QUIET=True)
KEY_POS = [120, 355, 385, 434, 513, 523, 530]

def heavy_atoms(res):
    return [a for a in res.get_atoms() if a.element != "H"]

def contacts(pdb, chain_id):
    s = p.get_structure(pdb, f"structures/{pdb}.pdb")
    chain = next(s.get_models())[chain_id]
    ibp = next(r for r in chain.get_residues() if r.get_resname() == "IBP")
    lig_atoms = heavy_atoms(ibp)
    close, hbonds = {}, []
    for res in chain.get_residues():
        if res.id[0] != " ":
            continue
        for a in heavy_atoms(res):
            for la in lig_atoms:
                d = float(np.linalg.norm(a.get_coord() - la.get_coord()))
                if d <= 4.5:
                    if res.id[1] not in close or d < close[res.id[1]][1]:
                        close[res.id[1]] = (res.get_resname(), round(d, 2))
                if d <= 3.5 and a.element in ("N", "O") and la.element in ("N", "O"):
                    hbonds.append((res.get_resname(), res.id[1], a.get_name(), la.get_name(), round(d, 2)))
    hem = next((r for r in chain.get_residues() if r.get_resname() == "HEM"), None)
    fe_d = None
    if hem:
        fe = next(a for a in hem.get_atoms() if a.element == "FE")
        fe_d = {la.get_name(): round(float(np.linalg.norm(la.get_coord()-fe.get_coord())),2) for la in lig_atoms}
    keyres = {pos: (chain[(" ", pos, " ")].get_resname() if (" ", pos, " ") in chain else None) for pos in KEY_POS}
    y385 = chain[(" ", 385, " ")] if (" ", 385, " ") in chain else None
    y385_d = None
    if y385:
        oh = next((a for a in y385.get_atoms() if a.get_name() == "OH"), list(y385.get_atoms())[-1])
        y385_d = round(min(float(np.linalg.norm(oh.get_coord()-la.get_coord())) for la in lig_atoms),2)
    return {"pdb": pdb, "chain": chain_id, "ibp_resnum": ibp.id[1],
            "n_contacts_le4.5A": len(close), "contacts": dict(sorted(close.items())),
            "polar_contacts_le3.5A": hbonds, "heme_Fe_distances": fe_d,
            "key_positions": keyres, "Tyr385OH_to_IBP_min": y385_d}

out = []
for pdb, chains in [("1EQG", ["A","B"]), ("4PH9", ["A","B"]), ("4RS0", ["A"]), ("8ET0", ["A"])]:
    for ch in chains:
        r = contacts(pdb, ch); out.append(r)
        print("="*72); print(pdb, "chain", ch)
        print(" key residues:", r["key_positions"])
        print(" contacts (<=4.5A):", r["contacts"])
        print(" polar <=3.5A:", r["polar_contacts_le3.5A"])
        print(" Tyr385-OH min:", r["Tyr385OH_to_IBP_min"], "| Fe min:", (min(r["heme_Fe_distances"].values()) if r["heme_Fe_distances"] else None))
json.dump(out, open("results/struct_contacts.json","w"), indent=1)
