#!/usr/bin/env python3
"""Vectorized interface measurement for DX-2930 vs plasma kallikrein."""
import json
from pathlib import Path
import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

PDBDIR = Path("/app/analysis/structures/pdb")
OUT = Path("/app/analysis/tables")
AA3 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M",
}

def load(pdb):
    return MMCIFParser(QUIET=True).get_structure(pdb, str(PDBDIR/f"{pdb}.cif")), MMCIF2Dict(str(PDBDIR/f"{pdb}.cif"))

def auth_map(cif, chain):
    strands = cif["_pdbx_poly_seq_scheme.pdb_strand_id"]
    auth = cif["_pdbx_poly_seq_scheme.auth_seq_num"]
    seq = cif["_pdbx_poly_seq_scheme.seq_id"]
    mon = cif["_pdbx_poly_seq_scheme.mon_id"]
    m = {}
    for s,a,q,mm in zip(strands, auth, seq, mon):
        if s == chain and a not in (".","?"):
            m[int(a)] = (int(q), mm)
    return m

def offset_entity(cif, entity="1"):
    ref_to_ent = dict(zip(cif["_struct_ref.id"], cif["_struct_ref.entity_id"]))
    for r,b,sb in zip(cif["_struct_ref_seq.ref_id"], cif["_struct_ref_seq.db_align_beg"], cif["_struct_ref_seq.seq_align_beg"]):
        if ref_to_ent.get(r)==entity:
            return int(b) - int(sb)  # uniprot = label_seq_id + offset
    return None

def res_atoms(res):
    coords=[]; names=[]
    for a in res.get_atoms():
        if a.element=="H":
            continue
        coords.append(a.coord)
        names.append(a.get_name())
    if not coords:
        return np.zeros((0,3)), []
    return np.asarray(coords, float), names

def chain_res(model, chain):
    rows=[]
    for r in model[chain].get_residues():
        if r.id[0] != " ":
            continue
        c, names = res_atoms(r)
        if len(c)==0:
            continue
        rows.append({"res": r, "seq": r.id[1], "resname": r.get_resname(), "aa": AA3.get(r.get_resname(),"X"), "coords": c, "names": names})
    return rows

def min_dists(A, B):
    """For each residue in A, min distance to any atom in B residues, and argmin residue.
    A, B lists of coord arrays. Uses per-residue broadcasting but residues are small.
    """
    # stack B
    bcoords = np.concatenate([b["coords"] for b in B], axis=0)
    bres = np.concatenate([np.full(len(b["coords"]), i, dtype=int) for i,b in enumerate(B)])
    out=[]
    for a in A:
        # (na, nb)
        d = np.linalg.norm(a["coords"][:,None,:] - bcoords[None,:,:], axis=2)
        flat = int(np.argmin(d))
        i,j = divmod(flat, d.shape[1])
        out.append((float(d[i,j]), int(bres[j]), a["names"][i], B[int(bres[j])]["names"][j] if False else None))
        # atom name on B
        # recompute j within residue
    # The None atom name is sloppy; fix below in a cleaner second pass only for contacts.
    return out

def interface(pdb, triples, cutoff=4.5):
    st, cif = load(pdb)
    model = st[0]
    print(pdb, "chains", list(model.child_dict))
    off = offset_entity(cif, "1")
    all_contacts=[]; all_para=[]
    for ag, hc, lc in triples:
        AG = chain_res(model, ag)
        H = chain_res(model, hc)
        L = chain_res(model, lc)
        amap = auth_map(cif, ag)
        hmap = auth_map(cif, hc)
        lmap = auth_map(cif, lc)
        # stack antibody atoms with chain tag
        def stack(rows, tag):
            coords=[]; owner=[]
            for i,r in enumerate(rows):
                coords.append(r["coords"])
                owner.append(np.full(len(r["coords"]), i, dtype=int))
            return np.concatenate(coords), np.concatenate(owner), tag
        hc_c, hc_o, _ = stack(H, "H")
        lc_c, lc_o, _ = stack(L, "L")
        ab_c = np.concatenate([hc_c, lc_c])
        ab_o = np.concatenate([hc_o, lc_o+10_000])  # light offset
        contacts=[]
        for a in AG:
            d = np.linalg.norm(a["coords"][:,None,:] - ab_c[None,:,:], axis=2)
            mind = float(d.min())
            if mind > cutoff:
                continue
            # heavy / light split
            nH = hc_c.shape[0]
            dH = d[:, :nH]
            dL = d[:, nH:]
            minH = float(dH.min()) if dH.size else 99
            minL = float(dL.min()) if dL.size else 99
            # contacting antibody residues
            mask = d.min(axis=0) <= cutoff
            owners = ab_o[mask]
            h_idx = sorted(set(int(x) for x in owners if x < 10_000))
            l_idx = sorted(set(int(x-10_000) for x in owners if x >= 10_000))
            label, mon = amap.get(a["seq"], (None, None))
            uniprot = (label + off) if label is not None else None
            def pack(rows, idxs, dists_rowmin_source):
                packed=[]
                for i in idxs:
                    # min dist from this ag residue to that ab residue
                    # compute quickly
                    rr = rows[i]
                    dd = np.linalg.norm(a["coords"][:,None,:]-rr["coords"][None,:,:], axis=2)
                    flat=int(np.argmin(dd)); ii,jj=divmod(flat, dd.shape[1])
                    lab, _ = (hmap if rows is H else lmap).get(rr["seq"], (rr["seq"], None))
                    packed.append({
                        "resseq": rr["seq"],
                        "label_seq": lab,
                        "resname": rr["resname"],
                        "aa": rr["aa"],
                        "dist": round(float(dd[ii,jj]), 3),
                        "atoms": [a["names"][ii], rr["names"][jj]],
                    })
                packed.sort(key=lambda x: x["dist"])
                return packed
            contacts.append({
                "pdb": pdb, "ag_chain": ag,
                "auth_resseq": a["seq"], "resname": a["resname"], "aa": a["aa"],
                "label_seq_id": label, "uniprot_pos": uniprot,
                "min_dist": round(mind,3),
                "min_heavy": round(minH,3), "min_light": round(minL,3),
                "heavy": pack(H, h_idx, None),
                "light": pack(L, l_idx, None),
            })
        # paratope
        ag_c = np.concatenate([a["coords"] for a in AG])
        para=[]
        for tag, rows, cmap in (("H", H, hmap), ("L", L, lmap)):
            for r in rows:
                d = np.linalg.norm(r["coords"][:,None,:]-ag_c[None,:,:], axis=2)
                mind=float(d.min())
                if mind<=cutoff:
                    lab,_=cmap.get(r["seq"], (r["seq"], None))
                    para.append({"pdb":pdb,"chain_kind":tag,"resseq":r["seq"],"label_seq":lab,
                                  "aa":r["aa"],"resname":r["resname"],"min_dist":round(mind,3)})
        print(f"{pdb} {ag}/{hc}/{lc} antigen_residues<={cutoff}: {len(contacts)} paratope: {len(para)} offset {off}")
        all_contacts.append(contacts)
        all_para.append(para)
    return all_contacts, all_para

def find_catalytic(pdb, chain):
    st,_=load(pdb)
    rows=[]
    for r in st[0][chain].get_residues():
        if r.id[0]==" ":
            rows.append(r)
    seq="".join(AA3.get(r.get_resname(),"X") for r in rows)
    print(pdb, chain, "len", len(seq), seq)
    for motif in ["TAAHC","GDSGGP","DIAL"]:
        i=seq.find(motif)
        print(" ", motif, "idx", i, "auth", rows[i].id[1] if i>=0 else None, "res", rows[i].get_resname() if i>=0 else None)
    return rows, seq

def geom(pdb, chain, his_n, asp_n, ser_n):
    st,_=load(pdb)
    ch=st[0][chain]
    def get(n):
        for r in ch.get_residues():
            if r.id[0]==" " and r.id[1]==n:
                return r
        raise KeyError(n)
    H,D,S=get(his_n),get(asp_n),get(ser_n)
    def d(a,b):
        return float(np.linalg.norm(a.coord-b.coord))
    out={
        "pdb":pdb,"chain":chain,
        "HIS_ND1_ASP_OD1": round(d(H["ND1"], D["OD1"]),3),
        "HIS_ND1_ASP_OD2": round(d(H["ND1"], D["OD2"]),3),
        "HIS_NE2_SER_OG": round(d(H["NE2"], S["OG"]),3),
        "SER_OG_HIS_NE2": round(d(S["OG"], H["NE2"]),3),
    }
    # S1 pocket residues: Asp189 equivalent. Find D near sequence GDSGG? We'll locate later.
    # nearest non-water heteroatom to SER OG across whole model
    best=1e9; info=None
    for och in st[0]:
        for r in och.get_residues():
            if r.get_resname() in ("HOH","WAT","DOD"):
                continue
            if r.id[0]==" " and r.get_resname() in AA3:
                continue
            for a in r.get_atoms():
                if a.element=="H":
                    continue
                dist=d(a, S["OG"])
                if dist<best:
                    best=dist
                    info={"chain":och.id,"resname":r.get_resname(),"resid":str(r.id),"atom":a.get_name(),"dist":round(dist,3)}
    out["nearest_nonprotein_to_SER_OG"]=info
    # also distance of SER OG to benzamidine if present: already included
    # occluded active site: is any antibody atom within 8A of SER OG / HIS NE2?
    ab_close=[]
    for och in st[0]:
        if och.id==chain:
            continue
        # skip if chain looks like protein of same entity? include all other protein
        for r in och.get_residues():
            if r.id[0]!=" " or r.get_resname() not in AA3:
                continue
            coords=np.array([a.coord for a in r.get_atoms() if a.element!="H"])
            if len(coords)==0: continue
            md=float(np.linalg.norm(coords-S["OG"].coord, axis=1).min())
            if md<=8:
                ab_close.append((och.id, r.id[1], r.get_resname(), round(md,3)))
    ab_close.sort(key=lambda x: x[3])
    out["protein_other_chain_within_8A_of_SER_OG"]=ab_close[:20]
    print(json.dumps(out, indent=2))
    return out

if __name__=="__main__":
    c1,p1=interface("4OGY", [("A","H","L"),("B","M","N")])
    c2,p2=interface("4OGX", [("A","H","L")])
    find_catalytic("4OGY","A")
    find_catalytic("2ANY","A")
    # catalytic auth numbers will be printed; compute geometry after we know them
    blob={"4OGY_contacts":c1,"4OGY_paratope":p1,"4OGX_contacts":c2,"4OGX_paratope":p2}
    (OUT/"interface_fast.json").write_text(json.dumps(blob))
    print("wrote", OUT/"interface_fast.json", "bytes", (OUT/"interface_fast.json").stat().st_size)
