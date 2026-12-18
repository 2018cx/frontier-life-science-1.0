"""Archive-scope construct audit and coordinate contact calculation."""
import csv
import hashlib
import json
from pathlib import Path

from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
ids = json.loads((DATA / "pdb_search_scope.json").read_text())


def list_value(data, key):
    value = data.get(key, [])
    return value if isinstance(value, list) else [value]


rows = []
for pdb_id in ids:
    path = DATA / "rcsb" / f"{pdb_id}.cif"
    data = MMCIF2Dict(str(path))
    title = list_value(data, "_struct.title")
    methods = list_value(data, "_exptl.method")
    resolutions = list_value(data, "_em_3d_reconstruction.resolution")
    chem = list(zip(list_value(data, "_chem_comp.id"), list_value(data, "_chem_comp.name")))
    names = " | ".join(name for _, name in chem)
    refs = set(list_value(data, "_struct_ref.pdbx_db_accession"))
    polymer_sequences = [seq.replace("\n", "").replace(" ", "") for seq in
                         list_value(data, "_entity_poly.pdbx_seq_one_letter_code_can")
                         if "X" not in seq]
    chains = set(list_value(data, "_pdbx_poly_seq_scheme.pdb_strand_id"))
    # The exact target witness is both aa identity and sequence identity lengths.
    witness = []
    for i, chain in enumerate(list_value(data, "_pdbx_poly_seq_scheme.pdb_strand_id")):
        nums = list_value(data, "_pdbx_poly_seq_scheme.seq_id")
        nums_at = list_value(data, "_pdbx_poly_seq_scheme.auth_seq_num")
        mons = list_value(data, "_pdbx_poly_seq_scheme.mon_id")
        if len(nums) == 0:
            continue
        # Read parallel lists only within their common valid range.
        if i >= min(len(nums), len(nums_at), len(mons)):
            continue
        if nums[i] in {"310", "311", "312", "313", "507", "508", "509"}:
            witness.append((chain, nums[i], nums_at[i] if i < len(nums_at) else "?",
                            mons[i] if i < len(mons) else "?"))
    target_aligned = [seq[307:318] for seq in polymer_sequences if len(seq) > 318]
    rows.append(dict(pdb_id=pdb_id, file_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                     title=title, method=methods, resolution_A=resolutions,
                     references=";".join(sorted(refs)), ivacaftor_VX7_modeled=("VX7" in {x for x, _ in chem}
                     and "VX7" in set(list_value(data, "_atom_site.label_comp_id"))),
                     title_mentions_ivacaftor=("ivacaftor" in " ".join(title).lower()),
                     chemical_name_mentions_ivacaftor=("ivacaftor" in names.lower()),
                     title_mentions_F312del=("F312DEL" in " ".join(title).upper()),
                     any_construct_deletes_312=any(len(seq) < 1480 and len(seq) > 400 and seq[306:310] == "SAFS"
                                                   for seq in polymer_sequences),
                     aligned_308_to_318=" | ".join(target_aligned),
                     polymer_chains=";".join(sorted(chains)), local_polymer_witness=witness))


with (OUT / "pdb_construct_audit.json").open("w") as handle:
    json.dump(rows, handle, indent=2)
    handle.write("\n")
for row in rows:
    if row["ivacaftor_VX7_modeled"]:
        print("IVACAK", row)


contacts = []
for pdb_id in ["6O2P", "8EIQ"]:
    path = DATA / "rcsb" / f"{pdb_id}.cif"
    structure = MMCIFParser(QUIET=True).get_structure(pdb_id, str(path))
    for chain in structure[0]:
        for residue in chain:
            if residue.get_resname() != "PHE" or residue.id[1] != 312:
                continue
            for other_chain in structure[0]:
                for ligand in other_chain:
                    if ligand.get_resname() != "VX7":
                        continue
                    distances = {(atom.get_name(), lig_atom.get_name()): float(np.linalg.norm(atom.get_coord() - lig_atom.get_coord()))
                                 for atom in residue if atom.element != "H"
                                 for lig_atom in ligand if lig_atom.element != "H"}
                    distance, pair = min((value, key) for key, value in distances.items())
                    contacts.append(dict(pdb_id=pdb_id, phe_chain=chain.id, phe_auth_seq=residue.id[1],
                                         ligand_chain=other_chain.id, ligand_auth_seq=ligand.id[1],
                                         ligand_comp=ligand.get_resname(), ligand_heavy_atoms=len(ligand),
                                         min_heavy_distance_A=distance, closest_pair=":".join(pair),
                                         n_heavy_pairs_within_4A=sum(value <= 4 for value in distances.values()),
                                         contact_is_prediction_not_F312del_engagement=True))
with (OUT / "ivacaftor_Phe312_contacts.csv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(contacts[0]))
    writer.writeheader()
    writer.writerows(contacts)
print("NTOTAL", len(rows), "containing mode", len([x for x in rows if x["ivacaftor_VX7_modeled"]]))
for row in contacts:
    print("CONTACT", row)
with (DATA / "uniprot_P13569.json").open() as handle:
    up = json.load(handle)
local = []
for i in range(299, 320):
    amino = up["sequence"]["value"][i - 1]
    local.append((i, amino))
seq_audit = dict(accession="P13569", entryVersion=up["entryAudit"]["entryVersion"],
                 sequenceVersion=up["entryAudit"]["sequenceVersion"],
                 sequenceLength=up["sequence"]["length"], local_positions=local,
                 sequence_308_318=up["sequence"]["value"][307:318],
                 helix_feature=[feature for feature in up["features"]
                                if feature["type"] == "Transmembrane" and
                                feature["location"]["start"]["value"] == 299])
(OUT / "uniprot_sequence_audit.json").write_text(json.dumps(seq_audit, indent=2) + "\n")
