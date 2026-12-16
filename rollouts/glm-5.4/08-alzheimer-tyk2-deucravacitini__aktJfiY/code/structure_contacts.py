"""Heavy-atom contacts and deposited-map values for PDB 6NZP."""
from pathlib import Path
import json
import numpy as np
import gemmi
from Bio.PDB import PDBParser

ROOT = Path("/app/analysis")
structure = PDBParser().get_structure("tyk2", str(ROOT / "6NZP.pdb"))[0]

def is_polar_pair(lig, protein):
    return (
        (lig.startswith("N") and protein.startswith("O"))
        or (lig.startswith("O") and protein.startswith("N"))
        or (lig.startswith("N") and protein.startswith("N"))
    )

out = {}
for chain in structure:
    lig = [
        a for a in chain.get_atoms()
        if a.get_parent().get_resname() == "LB7" and a.element != "H"
    ]
    if not lig:
        continue
    contacts = []
    for la in lig:
        for pa in chain.get_atoms():
            residue = pa.get_parent()
            if residue.get_resname() in ("LB7", "HOH") or pa.element == "H":
                continue
            distance = float(np.linalg.norm(la.coord - pa.coord))
            if distance <= 4.0:
                contacts.append({
                    "ligand_atom": la.get_name(),
                    "protein_atom": pa.get_name(),
                    "residue": f"{residue.get_resname()}{residue.id[1]}",
                    "distance_A": round(distance, 3),
                })
    out[chain.id] = contacts

polar = {
    chain: [
        c for c in contacts
        if c["distance_A"] <= 3.6 and is_polar_pair(c["ligand_atom"], c["protein_atom"])
    ]
    for chain, contacts in out.items()
}
(ROOT / "6NZP_heavy_contacts.json").write_text(json.dumps(out, indent=2))
(ROOT / "6NZP_polar_contacts.json").write_text(json.dumps(polar, indent=2))

map_ = gemmi.read_ccp4_map(str(ROOT / "6nzp.ccp4"))
map_.setup(0)
values = {}
for chain in structure:
    for atom in chain.get_atoms():
        if atom.get_parent().get_resname() == "LB7" and atom.element != "H":
            values[f"{chain.id}:{atom.get_parent().id[1]}:{atom.get_name()}"] = float(
                map_.grid.interpolate_value(gemmi.Position(*atom.coord))
            )
(ROOT / "6NZP_ligand_map_values.json").write_text(json.dumps(values, indent=2))
vals = np.array(list(values.values()))
print("Ligand heavy atoms:", len(vals))
print("Map value quantiles:", np.quantile(vals, [0, .25, .5, .75, 1]).tolist())
print("Fraction >0:", float((vals > 0).mean()), ">1 sigma:", float((vals > 0.20026736).mean()))
for chain, contacts in out.items():
    residues = sorted({c["residue"] for c in contacts}, key=lambda x: int(x[3:]))
    print(chain, "contacts:", len(contacts), "residues:", residues)
    print(chain, "polar:", polar[chain])
