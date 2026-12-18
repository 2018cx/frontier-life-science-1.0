#!/usr/bin/env python3
"""Contact and interface analysis for 3TCT TTR-tafamidis (3MI), one altloc per site."""
import csv, json, math
from collections import defaultdict, Counter
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree

def first(d, name):
    v = d[name]
    return v[0] if isinstance(v, list) else v

def frac_to_orth(cell):
    a, b, c, alpha, beta, gamma = cell
    alpha, beta, gamma = map(math.radians, (alpha, beta, gamma))
    cos_a, cos_b, cos_g = math.cos(alpha), math.cos(beta), math.cos(gamma)
    sin_g = math.sin(gamma)
    vol = a * b * c * math.sqrt(1 - cos_a**2 - cos_b**2 - cos_g**2 + 2*cos_a*cos_b*cos_g)
    return np.array([
        [a, b*cos_g, c*cos_b],
        [0, b*sin_g, c*(cos_a - cos_b*cos_g)/sin_g],
        [0, 0, vol/(a*b*sin_g)],
    ])

VDW = {"H":1.2,"C":1.7,"N":1.55,"O":1.52,"S":1.8,"F":1.47,"CL":1.75,"BR":1.85,"I":1.98}

def sasa(xyz, rad, probe=1.4, n_sphere=80):
    pts=[]
    ga=math.pi*(3-math.sqrt(5))
    for i in range(n_sphere):
        y=1-(i/(n_sphere-1))*2
        r=math.sqrt(max(0.0,1-y*y))
        th=ga*i
        pts.append([math.cos(th)*r, y, math.sin(th)*r])
    pts=np.array(pts)
    R=rad+probe
    n=len(xyz)
    tree=cKDTree(xyz)
    cutoff=float(R.max()*2+0.05)
    neigh=[[] for _ in range(n)]
    for i,j in tree.query_pairs(cutoff):
        if np.linalg.norm(xyz[i]-xyz[j]) < R[i]+R[j]:
            neigh[i].append(j); neigh[j].append(i)
    areas=np.zeros(n)
    for i in range(n):
        samples=xyz[i]+pts*R[i]
        js=neigh[i]
        if not js:
            areas[i]=4*math.pi*R[i]**2
            continue
        nxyz=xyz[js]; nrad2=R[js]**2
        free=0
        for s in samples:
            if np.all(np.sum((nxyz-s)**2, axis=1) >= nrad2):
                free+=1
        areas[i]=4*math.pi*R[i]**2*(free/n_sphere)
    return areas

def main():
    path="/tmp/3TCT.cif"
    d=MMCIF2Dict(path)
    cell=tuple(float(first(d,k)) for k in [
        "_cell.length_a","_cell.length_b","_cell.length_c",
        "_cell.angle_alpha","_cell.angle_beta","_cell.angle_gamma"])
    M=frac_to_orth(cell)
    ids=d["_pdbx_struct_oper_list.id"]
    if isinstance(ids,str): ids=[ids]
    def col(name):
        v=d[name]
        return [v] if isinstance(v,str) else list(v)
    ops={}
    mats=["matrix[1][1]","matrix[1][2]","matrix[1][3]","vector[1]",
          "matrix[2][1]","matrix[2][2]","matrix[2][3]","vector[2]",
          "matrix[3][1]","matrix[3][2]","matrix[3][3]","vector[3]"]
    cols={m: col(f"_pdbx_struct_oper_list.{m}") for m in mats}
    for i,oid in enumerate(ids):
        R=np.array([
            [float(cols["matrix[1][1]"][i]), float(cols["matrix[1][2]"][i]), float(cols["matrix[1][3]"][i])],
            [float(cols["matrix[2][1]"][i]), float(cols["matrix[2][2]"][i]), float(cols["matrix[2][3]"][i])],
            [float(cols["matrix[3][1]"][i]), float(cols["matrix[3][2]"][i]), float(cols["matrix[3][3]"][i])],
        ])
        t=np.array([float(cols["vector[1]"][i]), float(cols["vector[2]"][i]), float(cols["vector[3]"][i])])
        ops[str(oid)]=(R,t)

    st=MMCIFParser(QUIET=True).get_structure("3TCT", path)[0]
    # protein atoms, all altloc default (BioPython disordered picks highest occ; protein shouldn't be disordered much)
    records=[]
    for opid, (R,t) in ops.items():
        for ch in st:
            if ch.id not in ("A","B"): continue
            for res in ch.get_residues():
                if res.id[0] != " ":
                    continue
                for atom in res.get_atoms():
                    el=(atom.element or atom.get_name()[0]).upper()
                    if el=="H": continue
                    xyz=atom.get_vector().get_array()
                    frac=np.linalg.solve(M, xyz)
                    cart=M@(R@frac+t)
                    records.append({
                        "sub": f"{ch.id}{opid}",
                        "resname": res.resname,
                        "resseq": int(res.id[1]),
                        "atom": atom.get_name().strip(),
                        "elem": el,
                        "xyz": cart,
                        "r": VDW.get(el, 1.7),
                        "kind": "prot",
                    })
    # ligands: keep altloc A only, chains A and B, both symmetry ops would DUPLICATE
    # Because op2 maps chain A alt B onto the same coordinates as chain A alt A? 
    # Check: chain A alt A centroid z=-5.6 and chain A alt B also z=-5.6 but mirrored.
    # op2 (-x,-y,z) maps alt A to alt B coordinates. So applying both ops duplicates poses.
    # Use op1 only for ligands of both chains (two sites), altloc A only.
    # BUT Bio.PDB only kept alt A. So if we apply both ops we get 4 copies = 2 sites x 2 symmetry images of same pose.
    # The two real sites are chain A and chain B under op1. Symmetry op2 rebuilds the other two protein subunits
    # and would map ligands onto the opposite orientation of the SAME two sites.
    # Therefore ligands should be taken from op1 only (alt A). Protein from both ops.
    lig_src=[]
    for ch in st:
        if ch.id not in ("A","B"): continue
        for res in ch.get_residues():
            if res.resname!="3MI": continue
            for atom in res.get_atoms():
                el=(atom.element or "C").upper()
                if el=="H": continue
                # disordered: get all altlocs
                if atom.is_disordered():
                    alts=list(atom.disordered_get_list())
                else:
                    alts=[atom]
                for at in alts:
                    if at.get_altloc() not in ("A"," "):
                        continue
                    lig_src.append((ch.id, res, at, el))
    print("ligand atoms alt A (asu)", len(lig_src))
    # only op 1
    R,t=ops["1"]
    for chid, res, atom, el in lig_src:
        xyz=atom.get_vector().get_array()
        frac=np.linalg.solve(M, xyz)
        cart=M@(R@frac+t)
        records.append({
            "sub": f"{chid}1",
            "resname": "3MI",
            "resseq": int(res.id[1]),
            "atom": atom.get_name().strip(),
            "elem": el,
            "xyz": cart,
            "r": VDW.get(el, 1.7),
            "kind": "lig",
            "occ": atom.get_occupancy(),
        })
    prot=[r for r in records if r["kind"]=="prot"]
    lig=[r for r in records if r["kind"]=="lig"]
    print("prot atoms tetramer", len(prot), "subs", sorted(set(r["sub"] for r in prot)))
    print("lig atoms", len(lig), "by chain", Counter(r["sub"] for r in lig))
    cents={}
    for r in lig:
        cents.setdefault(r["sub"], []).append(r["xyz"])
    for k,v in cents.items():
        print(" centroid", k, np.round(np.mean(v,0),2), "n", len(v))
    if len(cents)==2:
        ks=list(cents)
        sep=float(np.linalg.norm(np.mean(cents[ks[0]],0)-np.mean(cents[ks[1]],0)))
        print("site separation", round(sep,3))

    pxyz=np.stack([r["xyz"] for r in prot])
    tree=cKDTree(pxyz)
    contacts=[]
    for L in lig:
        for i in tree.query_ball_point(L["xyz"], 4.0):
            P=prot[i]
            dist=float(np.linalg.norm(L["xyz"]-P["xyz"]))
            contacts.append({
                "lig_site": L["sub"], "lig_atom": L["atom"], "lig_elem": L["elem"],
                "prot_sub": P["sub"], "resname": P["resname"], "resseq": P["resseq"],
                "prot_atom": P["atom"], "prot_elem": P["elem"], "dist": round(dist,3),
            })
    print("atom contacts <4A", len(contacts))
    # residue min
    resmin={}
    for c in contacts:
        k=(c["lig_site"], c["prot_sub"], c["resname"], c["resseq"])
        resmin[k]=min(resmin.get(k,9), c["dist"])
    rows=[{"lig_site":k[0],"prot_sub":k[1],"resname":k[2],"resseq":k[3],"min_dist":round(v,3)}
          for k,v in sorted(resmin.items(), key=lambda kv: kv[1])]
    print("residue contacts")
    for r in rows:
        if r["min_dist"]<=4.0:
            print(f"  site {r['lig_site']} {r['prot_sub']} {r['resname']}{r['resseq']} {r['min_dist']}")
    hb=[c for c in contacts if c["lig_elem"] in ("N","O") and c["prot_elem"] in ("N","O") and c["dist"]<=3.5]
    print("polar <=3.5", len(hb))
    for c in sorted(hb, key=lambda x: x["dist"]):
        print(f"  {c['dist']} {c['lig_site']} {c['lig_atom']} -- {c['prot_sub']} {c['resname']}{c['resseq']} {c['prot_atom']}")

    # which subunits line each site
    print("subunits per site (residues <=4A)")
    for site in sorted(set(r["lig_site"] for r in rows)):
        subs=Counter(r["prot_sub"] for r in rows if r["lig_site"]==site)
        print(" ", site, dict(subs))

    # SASA protein pairs
    by=defaultdict(list)
    for r in prot:
        by[r["sub"]].append(r)
    alone={}
    for sub, ats in by.items():
        xyz=np.stack([a["xyz"] for a in ats]); rad=np.array([a["r"] for a in ats])
        ar=sasa(xyz, rad, n_sphere=64)
        alone[sub]=float(ar.sum())
        print("monomer SASA", sub, round(alone[sub],1))
    pair={}
    subs=sorted(by)
    for i in range(len(subs)):
        for j in range(i+1,len(subs)):
            si,sj=subs[i],subs[j]
            ats=by[si]+by[sj]
            xyz=np.stack([a["xyz"] for a in ats]); rad=np.array([a["r"] for a in ats])
            ar=sasa(xyz, rad, n_sphere=48)
            bsa=alone[si]+alone[sj]-float(ar.sum())
            pair[f"{si}-{sj}"]=round(bsa,1)
            print(f"BSA {si}-{sj} {bsa:.1f}")
    # ligand burial per site vs full tetramer protein
    burial={}
    prot_xyz=np.stack([a["xyz"] for a in prot])
    prot_rad=np.array([a["r"] for a in prot])
    for site, ats in defaultdict(list, {s:[a for a in lig if a["sub"]==s] for s in set(a["sub"] for a in lig)}).items():
        lxyz=np.stack([a["xyz"] for a in ats]); lrad=np.array([a["r"] for a in ats])
        alone_a=sasa(lxyz, lrad, n_sphere=120)
        both_xyz=np.vstack([prot_xyz, lxyz]); both_rad=np.concatenate([prot_rad, lrad])
        ar=sasa(both_xyz, both_rad, n_sphere=48)
        bound=float(ar[-len(ats):].sum()); free=float(alone_a.sum())
        burial[site]={"sasa_free":round(free,1),"sasa_bound":round(bound,1),
                      "fraction_buried":round(1-bound/free,3)}
        print("burial", site, burial[site])

    # closest approach of halogen atoms
    print("halogen contacts <=4.0")
    for c in contacts:
        if c["lig_elem"] in ("CL","BR","I","F") and c["dist"]<=4.0:
            print(f"  {c['dist']} {c['lig_atom']} {c['prot_sub']} {c['resname']}{c['resseq']} {c['prot_atom']}")

    out={
        "site_separation_A": sep if len(cents)==2 else None,
        "n_atom_contacts_4A": len(contacts),
        "pair_bsa_A2": pair,
        "monomer_sasa": {k: round(v,1) for k,v in alone.items()},
        "ligand_burial": burial,
        "residue_contacts": rows,
        "polar_contacts_3.5": hb,
    }
    json.dump(out, open("/app/analysis/tables/3tct_binding.json","w"), indent=2)
    with open("/app/analysis/tables/3tct_rescontacts.csv","w",newline="") as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("done")

if __name__=="__main__":
    main()
