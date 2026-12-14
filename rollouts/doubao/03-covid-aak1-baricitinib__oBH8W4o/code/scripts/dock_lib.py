import math
import numpy as np

def ad4_to_elem(t):
    t=t.strip().upper()
    two={"CL":"Cl","BR":"Br","MG":"Mg","ZN":"Zn","MN":"Mn","CA":"Ca","FE":"Fe","CU":"Cu"}
    if t in two: return two[t]
    c=t[0]
    if c in ("A","G","C"): return "C"   # aromatic C, or meeko CG0/G0 charge-classed carbons
    if c=="H": return "H"
    return c

def parse_pdbqt_poses_ordered(path):
    """Return list of poses; each pose is an ordered list of (element,(x,y,z)) for heavy atoms."""
    models=[]; cur=[]
    for l in open(path):
        if l.startswith("MODEL"): cur=[]
        elif l.startswith("ENDMDL"): models.append(cur)
        elif l.startswith(("ATOM","HETATM")):
            raw=l[77:80].strip()
            if raw=="G0": continue  # meeko 0.8 duplicate ring pseudo-atom
            elem=ad4_to_elem(raw)
            if elem=="H": continue
            cur.append((elem,(float(l[30:38]),float(l[38:46]),float(l[46:54]))))
    if cur and not models: models.append(cur)
    return models

def build_order_map(input_pdbqt, template_mol, template_names):
    """Map PDBQT heavy-atom order -> template atom index using element+coords."""
    import numpy as np
    inp=parse_pdbqt_poses_ordered(input_pdbqt)[0]
    conf=template_mol.GetConformer().GetPositions()
    elems=[a.GetSymbol() for a in template_mol.GetAtoms()]
    used=set(); mapping=[]; maxd=0
    for elem,xyz in inp:
        best=(9e9,None)
        for j,(e2,c2) in enumerate(zip(elems,conf)):
            if j in used or e2!=elem: continue
            d=float(np.linalg.norm(np.array(xyz)-c2))
            if d<best[0]: best=(d,j)
        if best[1] is None: raise RuntimeError("no match for "+elem)
        used.add(best[1]); mapping.append(best[1]); maxd=max(maxd,best[0])
    return mapping, maxd

def rmsd_to_crystal(ordered_pose, template_names, crystal):
    keys=[n for n in template_names if n in crystal]
    if len(keys)!=len(template_names):
        missing=set(template_names)-set(crystal)
        if missing: raise RuntimeError(f"missing crystal coords {missing}")
    d=np.array([p[1] for p in ordered_pose[:len(keys)]])
    c=np.array([crystal[n] for n in keys])
    return float(np.sqrt(((d-c)**2).sum(axis=1).mean())), len(keys)

def parse_affinity_table(logpath):
    out=[]
    for l in open(logpath):
        p=l.split()
        if len(p)>=4 and p[0].isdigit():
            try: out.append((int(p[0]), float(p[1]), float(p[2]), float(p[3])))
            except: pass
    return out

def receptor_contacts(ordered_pose, receptor_pdb, cutoff=4.0, hb_cut=3.5):
    res={}; hb=[]
    pts=[p[1] for p in ordered_pose]
    for l in open(receptor_pdb):
        if not l.startswith("ATOM"): continue
        elem=ad4_to_elem(l[77:80])
        if elem=="H": continue
        p=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
        d=min(math.dist(p,q) for q in pts)
        if d<=cutoff:
            key=(int(l[22:26]), l[17:20].strip())
            if key not in res or d<res[key]: res[key]=round(d,2)
            if d<=hb_cut and elem in ("N","O"): hb.append((key,round(d,2),elem))
    return res, hb
