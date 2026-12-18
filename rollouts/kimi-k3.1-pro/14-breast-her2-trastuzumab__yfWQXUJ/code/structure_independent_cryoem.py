"""Compare only trastuzumab chains A/B with HER2 chain E in experimental mmCIF models."""
import json
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB import PDBParser, MMCIFParser, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model

ROOT = Path("/app")


def one_letter(residue):
    return protein_letters_3to1.get(residue, residue[0] + residue[1:].lower())


def copy_chains(model, chain_ids):
    structure = Structure("copied")
    copied_model = Model(0)
    structure.add(copied_model)
    for chain_id in dict.fromkeys(chain_ids):
        copied_model.add(model[chain_id].copy())
    return structure


def burial(model, target, partners, sr):
    isolated = copy_chains(model, target)
    complexed = copy_chains(model, target + partners)
    sr.compute(isolated, level="A")
    sr.compute(complexed, level="A")
    key = lambda a: (a.parent.parent.id, a.parent.id, a.id)
    before = {key(a): a.sasa for a in isolated.get_atoms() if a.element != "H" and a.parent.id[0] == " "}
    after = {key(a): a.sasa for a in complexed.get_atoms() if a.element != "H" and a.parent.id[0] == " " and a.parent.parent.id == target}
    buried = defaultdict(float)
    for atom_key, sasa in before.items():
        buried[atom_key[1][1]] += sasa - after.get(atom_key, 0.0)
    return {"area_A2": sum(buried.values()), "n_residues_gt1A2": sum(v > 1 for v in buried.values()),
            "residues_A2": {str(k): v for k, v in sorted(buried.items()) if v > 1}}


results = {}
reference = PDBParser(QUIET=True).get_structure("1N8Z", ROOT / "data/pdb/1N8Z.pdb")[0]
reference_ab = ["".join(one_letter(r.resname) for r in reference[c] if r.id[0] == " ") for c in "AB"]
for identifier, expected_resolution in [("8PWH", 3.17), ("8Q6J", 3.30)]:
    path = ROOT / "data/pdb" / (identifier + ".cif")
    parser = MMCIFParser(QUIET=True)
    model = parser.get_structure(identifier, path)[0]
    lines = path.read_text().splitlines()
    fields = {}
    for field in ["_exptl.method", "_em_3d_reconstruction.resolution"]:
        line = next(line.strip() for line in lines if line.lower().startswith(field.lower()))
        fields[field] = line[len(field):].strip()
    assert float(fields["_em_3d_reconstruction.resolution"]) == expected_resolution
    assert fields["_exptl.method"] == "'ELECTRON MICROSCOPY'"
    sequences = {c: "".join(one_letter(r.resname) for r in model[c] if r.id[0] == " ") for c in "ABCDE"}
    assert [sequences[c] for c in "AB"] == reference_ab
    assert sequences["E"].startswith("TQVCTGTDMKLRLPASPETHLDMLRHLYQGCQVVQGNLELTYLPTNASLSFLQDI")
    result = {"resolution_A": expected_resolution, "experimental_method": fields["_exptl.method"],
              "trastuzumab_sequences_match_1N8Z": True, "her2_sequence_start": sequences["E"][:60],
              "pertuzumab_chains_used_in_interface": False}
    sr = ShrakeRupley(probe_radius=1.4, n_points=300)
    for antibody_chain in "AB":
        first_atoms = [a for a in model[antibody_chain].get_atoms() if a.element != "H" and a.parent.id[0] == " "]
        her2_atoms = [a for a in model["E"].get_atoms() if a.element != "H" and a.parent.id[0] == " "]
        contact_indices = cKDTree([a.coord for a in her2_atoms]).query_ball_point([a.coord for a in first_atoms], 4.5)
        pairs = []
        for i, indices in enumerate(contact_indices):
            for j in indices:
                a, b = first_atoms[i], her2_atoms[j]
                pairs.append((float(np.linalg.norm(a.coord - b.coord)), a.parent.id[1], a.parent.resname, a.id,
                              b.parent.id[1], b.parent.resname, b.id))
        pairs.sort()
        result[antibody_chain + "_HER2_E"] = {"heavy_atom_pair_count_le4.5": len(pairs),
            "pair_count_le3.5": sum(p[0] <= 3.5 for p in pairs), "minimum_distance_A": pairs[0][0],
            "closest_pair": pairs[0], "antibody_contact_residues": sorted(set(p[1] for p in pairs)),
            "HER2_contact_residues": sorted(set(p[4] for p in pairs))}
        result[antibody_chain + "_burial_by_AB_E"] = burial(model, antibody_chain, "ABE", sr)
    result["HER2_buried_by_A_B"] = burial(model, "E", "AB", sr)
    results[identifier] = result
    print(identifier, json.dumps(result, default=float), flush=True)
json.dump(results, open(ROOT / "analysis/structure_cryoem_metrics.json", "w"), indent=2, default=float)
print("CONTACT_METHOD_NOTE: heavy-atom coordinate contact <=4.5 A; no affinity, docking or efficacy inference")
