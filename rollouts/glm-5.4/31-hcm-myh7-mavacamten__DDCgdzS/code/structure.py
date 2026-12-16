"""Structural link between MYH7 and a small molecule, from RCSB PDB raw records.

Steps
1. Sequence search (RCSB search API, protein sequence of the UniProt entry) -> polymer entities.
2. For each entry, list non-polymer entities and resolve their chemical component InChIKey
   (RCSB data API). An entity counts as the drug only if its InChIKey equals the InChIKey of the
   PubChem record (chemical identity, not name matching).
3. Download the mmCIF, compute polymer residues with any atom within `cutoff` A of a ligand atom.
4. Map author residue numbers to UniProt numbering by aligning the entity sequence to the UniProt
   sequence, and cross-check the residue identity.
"""
import json
import pathlib
import re

import numpy as np
from Bio import Align
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from common import RAW, http_get, log, write_table

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA = "https://data.rcsb.org/rest/v1/core"
FILES = "https://files.rcsb.org/download"


def search_entries(sequence, identity=0.9, rows=250):
    query = {"query": {"type": "terminal", "service": "sequences",
                       "parameters": {"evalue_cutoff": 1, "identity_cutoff": identity,
                                      "sequence_type": "protein", "value": sequence}},
             "request_options": {"scoring_strategy": "sequence", "paginate": {"start": 0, "rows": rows},
                                 "results_verbosity": "verbose"},
             "return_type": "polymer_entity"}
    r = http_get(SEARCH, dest=RAW / "pdb_sequence_search.json", data=json.dumps(query),
                 headers={"Content-Type": "application/json"})
    out = {}
    for hit in r.json()["result_set"]:
        entry = hit["identifier"]
        for node in hit.get("services", [{}])[0].get("nodes", []):
            out[(entry, str(node.get("entity_id")))] = node.get("match_context", [{}])[0]
    log(f"PDB sequence search: {len(out)} polymer entities in {len({k[0] for k in out})} entries")
    return out


def chem_comp_inchikey(comp_id):
    dest = RAW / "chem_comp" / f"{comp_id}.json"
    dest.parent.mkdir(exist_ok=True)
    if not dest.exists():
        http_get(f"{DATA}/chem_comp/{comp_id}", dest=dest)
    return json.load(open(dest)).get("rcsb_chem_comp_descriptor", {}).get("InChIKey", "").lower()


def entries_with_ligand(entries, drug_inchikey, max_entries=60):
    """Return list of dicts for non-polymer entities whose InChIKey equals the drug's."""
    hits = []
    for entry in sorted(entries)[:max_entries]:
        dest = RAW / "pdb_entry" / f"{entry}.json"
        dest.parent.mkdir(exist_ok=True)
        if not dest.exists():
            http_get(f"{DATA}/entry/{entry}", dest=dest)
        ids = json.load(open(dest))["rcsb_entry_container_identifiers"].get("non_polymer_entity_ids", [])
        for eid in ids:
            d = RAW / "pdb_npe" / f"{entry}_{eid}.json"
            d.parent.mkdir(exist_ok=True)
            if not d.exists():
                http_get(f"{DATA}/nonpolymer_entity/{entry}/{eid}", dest=d)
            obj = json.load(open(d))
            comp = obj.get("rcsb_nonpolymer_entity", {}).get("pdbx_entity_nonpoly", {}).get("comp_id")
            if comp and chem_comp_inchikey(comp) == drug_inchikey.lower():
                hits.append({"entry": entry, "entity_id": eid, "comp_id": comp,
                             "asym_ids": obj["rcsb_nonpolymer_entity_container_identifiers"].get("asym_ids", [])})
                log(f"drug identified in {entry} entity {eid} comp {comp} (InChIKey match)")
    return hits


def cif_dict(entry):
    path = RAW / "pdb_cif" / f"{entry}.cif"
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        http_get(f"{FILES}/{entry}.cif", dest=path)
    return MMCIF2Dict(path), str(path)


def seq_scheme(cif):
    """rows of _pdbx_poly_seq_scheme as list of dicts (auth chain -> entity seq index)."""
    cols = ["asym_id", "entity_id", "seq_id", "mon_id", "pdb_strand_id", "auth_seq_num"]
    vals = [cif.get(f"_pdbx_poly_seq_scheme.{c}", []) for c in cols]
    return [dict(zip(cols, v)) for v in zip(*vals)]


def entity_sequence(cif, entity_id):
    ids = cif.get("_entity_poly.entity_id", [])
    seqs = cif.get("_entity_poly.pdbx_seq_one_letter_code_can", [])
    for i, s in zip(ids, seqs):
        if str(i) == str(entity_id):
            return s.replace("\n", "").replace(" ", "").upper()
    raise KeyError(f"entity {entity_id} not found")


def align_to_uniprot(entity_seq, uniprot_seq):
    """Return array a such that a[i] = UniProt position (1-based) of entity residue i+1, or 0."""
    al = Align.PairwiseAligner()
    al.mode = "local"
    al.open_gap_score = -11
    al.extend_gap_score = -1
    al.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    best = al.align(entity_seq, uniprot_seq)[0]
    mapping = np.zeros(len(entity_seq) + 1, dtype=int)
    ident = 0
    total = 0
    for (a0, a1), (u0, u1) in zip(best.aligned[0], best.aligned[1]):
        for k in range(a1 - a0):
            mapping[a0 + k + 1] = u0 + k + 1
            total += 1
            ident += entity_seq[a0 + k] == uniprot_seq[u0 + k]
    return mapping, (ident / total if total else 0.0), total


def contacts(entry, comp_id, cutoff=4.0, force_keys=()):
    """Residues with >=1 atom within `cutoff` A of any atom of a residue named comp_id.

    Residues whose (chain, auth number) is in `force_keys` are always kept (with their distance),
    so distances to sequence motifs can be measured even when they are far from the ligand."""
    _, path = cif_dict(entry)
    structure = MMCIFParser(QUIET=True).get_structure(entry, path)[0]
    lig_atoms = []
    for res in structure.get_residues():
        if res.resname.strip() == comp_id:
            lig_atoms.extend([(res.parent.id, a.get_coord()) for a in res.get_atoms()])
    if not lig_atoms:
        return [], []
    lig_xyz = np.array([c for _, c in lig_atoms])
    out = []
    for res in structure.get_residues():
        if res.resname.strip() == comp_id or res.id[0] != " ":
            continue
        xyz = np.array([a.get_coord() for a in res.get_atoms()])
        d = np.sqrt(((xyz[:, None, :] - lig_xyz[None, :, :]) ** 2).sum(-1)).min()
        if d <= cutoff or (res.parent.id, str(res.id[1])) in set(force_keys):
            out.append({"entry": entry, "chain": res.parent.id, "resname": res.resname.strip(),
                        "auth_seq_num": str(res.id[1]), "min_distance": round(float(d), 2),
                        "is_contact": bool(d <= cutoff)})
    return out, lig_xyz


def map_contacts(rows, cif, entity_id, uniprot_seq, mapping):
    scheme = {(r["pdb_strand_id"], r["auth_seq_num"]): r for r in seq_scheme(cif)}
    out = []
    for r in rows:
        key = (r["chain"], r["auth_seq_num"])
        s = scheme.get(key)
        if s is None or str(s["entity_id"]) != str(entity_id):
            r = dict(r, uniprot_pos=None, note="chain/number not in entity")
            out.append(r)
            continue
        upos = int(mapping[int(s["seq_id"])])
        r = dict(r, uniprot_pos=upos or None, entity_seq_id=int(s["seq_id"]))
        r["residue_consistent"] = bool(upos) and uniprot_seq[upos - 1] == r["resname"]
        if not r["residue_consistent"]:
            three = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
                     "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
                     "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
            r["residue_consistent"] = upos > 0 and uniprot_seq[upos - 1] == three.get(r["resname"], "X")
        out.append(r)
    return out


def analyse(hit, target):
    cif, _ = cif_dict(hit["entry"])
    eseq = entity_sequence(cif, hit["entity_id"])
    mapping, pid, n = align_to_uniprot(eseq, target["sequence"])
    # author numbers of residues that carry the P-loop motif in the UniProt sequence
    motif = [(m.start() + 1, m.end()) for m in re.finditer(r"G[A-Z]{4}GKT", target["sequence"])]
    motif_pos = {p for a, b in motif for p in range(a, b + 1)}
    scheme = seq_scheme(cif)
    force = {(r["pdb_strand_id"], r["auth_seq_num"]) for r in scheme
             if str(r["entity_id"]) == str(hit["entity_id"]) and mapping[int(r["seq_id"])] in motif_pos}
    rows, lig_xyz = contacts(hit["entry"], hit["comp_id"], force_keys=force)
    rows = map_contacts(rows, cif, hit["entity_id"], target["sequence"], mapping)
    log(f"{hit['entry']}: entity {hit['entity_id']} aligned over {n} residues ({pid:.3f} identity); "
        f"{len(rows)} contact residues")
    contacts_only = [r for r in rows if r["is_contact"]]
    motif_d = [r["min_distance"] for r in rows if not r["is_contact"]]
    return {"entry": hit["entry"], "entity_id": hit["entity_id"], "comp_id": hit["comp_id"],
            "aligned_residues": n, "identity": round(pid, 4), "n_contacts": len(contacts_only),
            "ligand_atoms": int(len(lig_xyz)),
            "motif_positions_uniprot": sorted(motif_pos),
            "observed_uniprot_positions": sorted({int(mapping[int(r["seq_id"])]) for r in scheme
                                                  if str(r["entity_id"]) == str(hit["entity_id"]) and mapping[int(r["seq_id"])]}),
            "min_distance_to_motif": min(motif_d) if motif_d else None,
            "ligand_centroid": [round(float(x), 2) for x in lig_xyz.mean(0)]}, contacts_only
