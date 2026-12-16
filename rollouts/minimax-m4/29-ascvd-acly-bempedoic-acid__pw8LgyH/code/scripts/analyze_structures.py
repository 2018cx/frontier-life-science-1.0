"""Extract bound ligands and their protein contact residues from the downloaded
mmCIF structures.  Contacts are heavy-atom pairs within 4.0 A.
Residue numbering uses both auth_seq_id and label_seq_id (the latter is the
position in the entity's canonical sequence, i.e. UniProt numbering for the
human ACLY constructs)."""
import gzip
import json
import os
import warnings

import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

warnings.filterwarnings("ignore")
PDBDIR = "/app/analysis/data/pdb"
OUT = "/app/analysis/out/structure_ligands.json"
CUTOFF = 4.0

results = {}
for fn in sorted(os.listdir(PDBDIR)):
    if not fn.endswith(".cif.gz"):
        continue
    pdb_id = fn.split(".")[0]
    path = os.path.join(PDBDIR, fn)
    d = MMCIF2Dict(gzip.open(path, "rt"))
    # ligand names from the chem_comp loop
    comp_ids = d.get("_chem_comp.id", [])
    comp_names = d.get("_chem_comp.name", [])
    comp_map = dict(zip(comp_ids, comp_names))
    ent_ids = d.get("_entity.id", [])
    ent_desc = d.get("_entity.pdbx_description", [])
    ent_map = dict(zip(ent_ids, ent_desc))
    # polymer entity -> uniprot
    ref_acc = d.get("_struct_ref.db_accession", [])
    ref_ent = d.get("_struct_ref.entity_id", [])
    ref_db = d.get("_struct_ref.db_name", [])
    uniprot = {e: a for e, a, db in zip(ref_ent, ref_acc, ref_db) if db.upper() == "UNIPROT"}

    parser = MMCIFParser(QUIET=True)
    try:
        st = parser.get_structure(pdb_id, gzip.open(path, "rt"))
    except Exception as e:  # noqa
        results[pdb_id] = {"error": str(e)}
        continue

    model = next(st.get_models())
    lig_info = {}
    for chain in model:
        for res in chain:
            hetflag = res.id[0].strip()
            if hetflag == "" or res.id[0] == "W" or res.resname in ("HOH", "DOD"):
                continue
            if res.resname in ("MG", "ZN", "MN", "CA", "NA", "CL", "K"):
                continue
            lig_atoms = [a for a in res if a.element != "H"]
            if not lig_atoms:
                continue
            key = "%s_%s_%s" % (chain.id, res.resname, res.id[1])
            contacts = {}
            for other_chain in model:
                for ores in other_chain:
                    if ores.id[0].strip() != "" and ores.resname not in ("HOH", "DOD"):
                        continue  # only protein/NA polymer
                    for oa in ores:
                        if oa.element == "H":
                            continue
                        for la in lig_atoms:
                            if la - oa <= CUTOFF:
                                rk = "%s:%s%s:%s" % (other_chain.id, ores.resname,
                                                     ores.id[1], ores.id[2].strip())
                                contacts.setdefault(rk, 0)
                                contacts[rk] += 1
                                break
            lig_info[key] = {
                "resname": res.resname,
                "name": comp_map.get(res.resname),
                "n_atoms": len(lig_atoms),
                "n_contacts": len(contacts),
                "contacts": contacts,
            }
    results[pdb_id] = {
        "title": (d.get("_struct.title", [""]) or [""])[0],
        "method": (d.get("_exptl.method", [""]) or [""])[0],
        "resolution": (d.get("_refine.ls_d_res_high", [""]) or [""])[0],
        "entities": ent_map,
        "uniprot": uniprot,
        "ligands": lig_info,
    }

json.dump(results, open(OUT, "w"), indent=1)

for pdb_id, r in results.items():
    print("=" * 70)
    print(pdb_id, "|", r.get("title", "")[:90])
    print("   uniprot:", r.get("uniprot"), "| entities:", r.get("entities"))
    for k, v in r.get("ligands", {}).items():
        print("   LIG %-22s %-28s atoms=%d contacts=%d" % (k, (v["name"] or "")[:28], v["n_atoms"], v["n_contacts"]))
        top = sorted(v["contacts"].items(), key=lambda x: -x[1])[:14]
        print("        ", ", ".join("%s(%d)" % (a, b) for a, b in top))
