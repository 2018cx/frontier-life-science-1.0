#!/usr/bin/env python3
from Bio.PDB import PDBParser
import numpy as np, json
out={}
for pid,chain in [('6FS6','A'),('6FS8','A')]:
    s=PDBParser(QUIET=True).get_structure(pid,f'/app/analysis/data/{pid}.pdb')[0][chain]
    lig=next(r for r in s if r.resname=='E4Z')
    prots=[r for r in s if r.id[0]==' ']
    polar=[]; close=[]
    for la in lig:
        if la.element=='H':continue
        for res in prots:
            for ra in res:
                if ra.element=='H':continue
                d=float(np.linalg.norm(la.coord-ra.coord))
                if d<=3.5 and la.element in ('N','O') and ra.element in ('N','O'):
                    polar.append({'lig_atom':la.name,'protein':f'{res.resname}{res.id[1]}','prot_atom':ra.name,'dist_A':round(d,2)})
                if d<=3.0: close.append((d,la.name,res.resname,res.id[1],ra.name))
    polar.sort(key=lambda x:x['dist_A']); close.sort()
    out[pid]={'polar_le_3p5':polar,'closest_pairs_le_3p0':[(round(d,2),la,rn,ri,pn) for d,la,rn,ri,pn in close[:12]]}
    print(pid,chain,'polar<=3.5')
    for x in polar: print(x)
    print('closest<=3.0')
    for x in close[:12]: print(round(x[0],2),x[1:])
json.dump(out,open('/app/analysis/outputs/direct_pocket_geometry.json','w'),indent=2)
