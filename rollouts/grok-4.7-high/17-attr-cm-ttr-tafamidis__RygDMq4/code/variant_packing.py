#!/usr/bin/env python3
"""Packing and steric-stress scores for ClinVar missense variants on the 3TCT tetramer."""
import json, math
from collections import defaultdict, Counter
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
from scipy.stats import mannwhitneyu, fisher_exact

AA={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
# side-chain heavy atom counts beyond CB (approximate volume rank)
# volume A^3 from literature-standard residue volumes (Zamyatnin / Creighton-like)
VOL={"G":60.1,"A":88.6,"S":89.0,"C":108.5,"D":111.1,"P":112.7,"N":114.1,"T":116.1,
     "E":138.4,"V":140.0,"Q":143.8,"H":153.2,"M":162.9,"I":166.7,"L":166.7,
     "K":168.6,"R":173.4,"F":189.9,"Y":193.6,"W":227.8}
# hydrophobicity Kyte-Doolittle
KD={"A":1.8,"R":-4.5,"N":-3.5,"D":-3.5,"C":2.5,"Q":-3.5,"E":-3.5,"G":-0.4,"H":-3.2,
    "I":4.5,"L":3.8,"K":-3.9,"M":1.9,"F":2.8,"P":-1.6,"S":-0.8,"T":-0.7,"W":-0.9,
    "Y":-1.3,"V":4.2}

def first(d,name):
    v=d[name]
    return v[0] if isinstance(v,list) else v

def orth(cell):
    a,b,c,alpha,beta,gamma=cell
    alpha,beta,gamma=map(math.radians,(alpha,beta,gamma))
    cos_a,cos_b,cos_g=math.cos(alpha),math.cos(beta),math.cos(gamma)
    sin_g=math.sin(gamma)
    vol=a*b*c*math.sqrt(max(1e-8,1-cos_a**2-cos_b**2-cos_g**2+2*cos_a*cos_b*cos_g))
    return np.array([[a,b*cos_g,c*cos_b],[0,b*sin_g,c*(cos_a-cos_b*cos_g)/sin_g],[0,0,vol/(a*b*sin_g)]])

def load_tetramer(path):
    d=MMCIF2Dict(path)
    cell=tuple(float(first(d,k)) for k in ["_cell.length_a","_cell.length_b","_cell.length_c","_cell.angle_alpha","_cell.angle_beta","_cell.angle_gamma"])
    M=orth(cell)
    ids=d["_pdbx_struct_oper_list.id"]
    if isinstance(ids,str): ids=[ids]
    def col(name):
        v=d[name]; return [v] if isinstance(v,str) else list(v)
    mats=["matrix[1][1]","matrix[1][2]","matrix[1][3]","vector[1]","matrix[2][1]","matrix[2][2]","matrix[2][3]","vector[2]","matrix[3][1]","matrix[3][2]","matrix[3][3]","vector[3]"]
    cols={m:col(f"_pdbx_struct_oper_list.{m}") for m in mats}
    ops={}
    for i,oid in enumerate(ids):
        R=np.array([[float(cols["matrix[1][1]"][i]),float(cols["matrix[1][2]"][i]),float(cols["matrix[1][3]"][i])],
                    [float(cols["matrix[2][1]"][i]),float(cols["matrix[2][2]"][i]),float(cols["matrix[2][3]"][i])],
                    [float(cols["matrix[3][1]"][i]),float(cols["matrix[3][2]"][i]),float(cols["matrix[3][3]"][i])]])
        t=np.array([float(cols["vector[1]"][i]),float(cols["vector[2]"][i]),float(cols["vector[3]"][i])])
        ops[str(oid)]=(R,t)
    st=MMCIFParser(QUIET=True).get_structure("t", path)[0]
    atoms=[]
    for opid,(R,tvec) in ops.items():
        for ch in st:
            if ch.id not in ("A","B"): continue
            for res in ch.get_residues():
                if res.id[0]!=" ": continue
                for atom in res.get_atoms():
                    el=(atom.element or atom.get_name()[0]).upper()
                    if el=="H": continue
                    alt=atom.get_altloc()
                    if atom.is_disordered():
                        # pick alt A or highest occ
                        chosen=None
                        for at in atom.disordered_get_list():
                            if at.get_altloc() in ("A"," "):
                                chosen=at; break
                        if chosen is None:
                            chosen=max(atom.disordered_get_list(), key=lambda a: a.get_occupancy() or 0)
                        atom=chosen
                        el=(atom.element or atom.get_name()[0]).upper()
                    xyz=atom.get_vector().get_array()
                    frac=np.linalg.solve(M, xyz)
                    cart=M@(R@frac+tvec)
                    atoms.append({
                        "sub": f"{ch.id}{opid}",
                        "resseq": int(res.id[1]),
                        "aa": AA.get(res.resname,"X"),
                        "atom": atom.get_name().strip(),
                        "elem": el,
                        "xyz": cart,
                        "bb": atom.get_name().strip() in ("N","CA","C","O","OXT"),
                    })
    return atoms

def sasa_per_atom(atoms, probe=1.4, n_sphere=48):
    VDW={"C":1.7,"N":1.55,"O":1.52,"S":1.8,"F":1.47,"CL":1.75}
    rad=np.array([VDW.get(a["elem"],1.7)+probe for a in atoms])
    xyz=np.stack([a["xyz"] for a in atoms])
    pts=[]
    ga=math.pi*(3-math.sqrt(5))
    for i in range(n_sphere):
        y=1-(i/(n_sphere-1))*2
        r=math.sqrt(max(0,1-y*y)); th=ga*i
        pts.append([math.cos(th)*r, y, math.sin(th)*r])
    pts=np.array(pts)
    tree=cKDTree(xyz)
    neigh=[[] for _ in range(len(atoms))]
    cutoff=float(rad.max()*2)
    for i,j in tree.query_pairs(cutoff):
        if np.linalg.norm(xyz[i]-xyz[j])<rad[i]+rad[j]:
            neigh[i].append(j); neigh[j].append(i)
    areas=np.zeros(len(atoms))
    for i in range(len(atoms)):
        samples=xyz[i]+pts*rad[i]
        js=neigh[i]
        if not js:
            areas[i]=4*math.pi*rad[i]**2; continue
        nxyz=xyz[js]; nrad2=rad[js]**2
        free=0
        for s in samples:
            if np.all(np.sum((nxyz-s)**2,axis=1)>=nrad2):
                free+=1
        areas[i]=4*math.pi*rad[i]**2*(free/n_sphere)
    return areas

def main():
    atoms=load_tetramer("/tmp/3TCT.cif")
    print("atoms", len(atoms), "subs", Counter(a["sub"] for a in atoms))
    # use subunit A1 as the residue frame; neighbors = all other atoms in tetramer
    a1=[a for a in atoms if a["sub"]=="A1"]
    others=[a for a in atoms if a["sub"]!="A1"]
    # also include other A1 atoms as intra neighbors excluding self residue
    print("computing SASA")
    areas=sasa_per_atom(atoms, n_sphere=36)
    # map area by (sub,resseq)
    for a,ar in zip(atoms, areas):
        a["sasa"]=float(ar)
    # monomer SASA: A1 alone
    areas_m=sasa_per_atom(a1, n_sphere=48)
    for a,ar in zip(a1, areas_m):
        a["sasa_mono"]=float(ar)
    # per residue
    res=defaultdict(lambda: {"aa":None,"sasa_tet":0.0,"sasa_mono":0.0,"n_heavy":0,"sc_atoms":[],"bb":[]})
    for a in a1:
        r=res[a["resseq"]]
        r["aa"]=a["aa"]
        r["sasa_mono"]+=a["sasa_mono"]
        r["n_heavy"]+=1
        if a["bb"] or a["atom"]=="CA":
            r["bb"].append(a)
        if not a["bb"]:
            r["sc_atoms"].append(a)
    # tetramer sasa for A1 atoms only
    for a in a1:
        res[a["resseq"]]["sasa_tet"] += a["sasa"]
    # neighbor counts: sidechain or CB within 5A of other subunit, and atoms within 4.5 of non-bonded
    oxyz=np.stack([a["xyz"] for a in others]) if others else np.zeros((0,3))
    otree=cKDTree(oxyz) if len(others) else None
    # all atoms tree for clash environment
    allxyz=np.stack([a["xyz"] for a in atoms])
    # index
    # For each residue, count other-subunit atoms within 4.5 of any side-chain/CB atom
    # and local packing density: number of heavy atoms within 6A of CA not in same residue
    ca_index={}
    for i,a in enumerate(atoms):
        if a["sub"]=="A1" and a["atom"]=="CA":
            ca_index[a["resseq"]]=i
    tree_all=cKDTree(allxyz)
    rows=[]
    for rs,r in res.items():
        ca=next(a for a in a1 if a["resseq"]==rs and a["atom"]=="CA")
        idxs=tree_all.query_ball_point(ca["xyz"], 7.0)
        n_pack=0
        for i in idxs:
            if not (atoms[i]["sub"]=="A1" and atoms[i]["resseq"]==rs):
                n_pack+=1
        # burial fraction
        burial=1 - (r["sasa_tet"]/r["sasa_mono"] if r["sasa_mono"]>1 else 0)
        iface_buried=r["sasa_mono"]-r["sasa_tet"]
        # contacts to other subunits
        n_inter=0
        if r["sc_atoms"] or True:
            probe_atoms=[a for a in a1 if a["resseq"]==rs]
            if otree is not None:
                for a in probe_atoms:
                    n_inter += len(otree.query_ball_point(a["xyz"], 4.5))
        rows.append({
            "mature_pos": rs,
            "aa": r["aa"],
            "vol": VOL[r["aa"]],
            "kd": KD[r["aa"]],
            "sasa_mono": round(r["sasa_mono"],1),
            "sasa_tet": round(r["sasa_tet"],1),
            "delta_sasa": round(iface_buried,1),
            "burial": round(burial,3),
            "n_atoms_within_7A_of_CA": n_pack,
            "n_intersubunit_atoms_4.5": n_inter,
            "core": burial>=0.8,
        })
    print("residues", len(rows), "core burial>=0.8", sum(r["core"] for r in rows))
    # variants
    variants=json.load(open("/app/analysis/tables/variants_mapped.json"))
    bypos={r["mature_pos"]:r for r in rows}
    scored=[]
    for v in variants:
        info=bypos.get(v["mature_pos"])
        if not info: 
            continue
        if v["alt"] not in VOL: 
            continue
        dvol=VOL[v["alt"]]-VOL[v["ref"]]
        dkd=KD[v["alt"]]-KD[v["ref"]]
        # stress: volume increase in a buried site
        stress=dvol * info["burial"]
        scored.append({
            **v,
            "burial": info["burial"],
            "delta_sasa": info["delta_sasa"],
            "n_pack": info["n_atoms_within_7A_of_CA"],
            "n_inter": info["n_intersubunit_atoms_4.5"],
            "core": info["core"],
            "dvol": round(dvol,1),
            "dkd": round(dkd,2),
            "stress": round(stress,2),
            "to_pro": v["alt"]=="P",
            "to_gly": v["alt"]=="G",
            "charge_flip": (v["ref"] in "DE" and v["alt"] in "KR") or (v["ref"] in "KR" and v["alt"] in "DE"),
        })
    P=[s for s in scored if s["grp"]=="P"]
    B=[s for s in scored if s["grp"]=="B"]
    print(f"scored P {len(P)} B {len(B)}")
    def summ(name, xs, key):
        if not xs:
            print(name, key, "empty"); return
        arr=np.array([x[key] for x in xs], float)
        print(f"  {name} {key}: median {np.median(arr):.3f} mean {arr.mean():.3f} n {len(arr)}")
    for key in ["burial","dvol","stress","n_pack","n_inter","dkd"]:
        summ("P", P, key)
        summ("B", B, key)
        if P and B:
            print("   MW P vs B", mannwhitneyu([x[key] for x in P],[x[key] for x in B], alternative="two-sided"))
    # pathogenic vs all non-pathogenic structured residues as background for burial of positions
    # position-level: max stress among pathogenic alleles, compare core enrichment
    path_pos=set(s["mature_pos"] for s in P)
    core_pos=set(r["mature_pos"] for r in rows if r["core"])
    allpos=set(r["mature_pos"] for r in rows)
    pi=len(path_pos & core_pos); pn=len(path_pos-core_pos)
    oi=len((allpos-path_pos)&core_pos); on=len((allpos-path_pos)-core_pos)
    oddsr,p=fisher_exact([[pi,pn],[oi,on]])
    print(f"path positions in core burial>=0.8: {pi}/{pi+pn} vs other {oi}/{oi+on} OR={oddsr:.3f} p={p:.4g}")
    # volume-increasing pathogenic in core
    def is_stress(s, thr=20):
        return s["dvol"]>=thr and s["burial"]>=0.7
    print("P with dvol>=20 and burial>=0.7", sum(is_stress(s) for s in P), "of", len(P))
    print("examples:")
    for s in sorted(P, key=lambda x: -x["stress"])[:15]:
        print(f"  {s['ref']}{s['precursor_pos']}{s['alt']} mature {s['mature_pos']} burial {s['burial']} dvol {s['dvol']} stress {s['stress']} inter {s['n_inter']} pack {s['n_pack']}")
    # class balance of features: to_pro, charge flip
    print("P to Pro", sum(s["to_pro"] for s in P), "charge flip", sum(s["charge_flip"] for s in P))
    print("B to Pro", sum(s["to_pro"] for s in B), "charge flip", sum(s["charge_flip"] for s in B))
    # Also: among pathogenic, is stress higher for alleles than a matched random? 
    # Compare distribution of burial of path positions vs non-path
    bP=[bypos[p]["burial"] for p in path_pos]
    bN=[bypos[p]["burial"] for p in allpos-path_pos]
    print("burial path pos median", np.median(bP), "other", np.median(bN), mannwhitneyu(bP,bN))
    packP=[bypos[p]["n_atoms_within_7A_of_CA"] for p in path_pos]
    packN=[bypos[p]["n_atoms_within_7A_of_CA"] for p in allpos-path_pos]
    print("pack path", np.median(packP), "other", np.median(packN), mannwhitneyu(packP, packN, alternative="greater"))
    json.dump({"residues": rows, "scored_variants": scored}, open("/app/analysis/tables/packing.json","w"))
    print("saved")

if __name__=="__main__":
    main()
