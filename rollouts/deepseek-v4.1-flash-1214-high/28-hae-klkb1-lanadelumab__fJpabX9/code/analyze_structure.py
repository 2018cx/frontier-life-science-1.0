from Bio.PDB import PDBParser
import numpy as np, json, gzip
from collections import defaultdict
from scipy.spatial import cKDTree

P='/app/data/raw/structures/4OGY.pdb.gz'
p=PDBParser(QUIET=True,PERMISSIVE=True)
with gzip.open(P,'rt') as f:s=p.get_structure('4OGY',f)
model=s[0]
bychain=defaultdict(list)
for c in model:
    for r in c:
        if r.id[0] != ' ': continue
        for a in r:
            if a.altloc not in (' ','A'): continue
            if a.element=='H': continue
            bychain[c.id].append((r.id[1],r.resname,a.get_name(),a.element,a.get_coord()))
print('chain atoms', {k:len(v) for k,v in bychain.items()})
for a in ['A','B']:
  for h in ['H','L','M','N']:
    if a not in bychain or h not in bychain: continue
    ca=np.array([x[4] for x in bychain[a]]); ch=np.array([x[4] for x in bychain[h]])
    t1=cKDTree(ca); t2=cKDTree(ch)
    res=[]
    for i,nbrs in enumerate(t1.query_ball_tree(t2,4.5)):
      for j in nbrs:
        d=float(np.linalg.norm(ca[i]-ch[j]))
        res.append((d,bychain[a][i][:4],bychain[h][j][:4]))
    if not res: continue
    print('\nPAIR',a,h,'min',round(min(x[0] for x in res),3),'n_atom_contacts',len(res))
    # residue pairs
    rp=defaultdict(list)
    for d,x,y in res: rp[(x[0],x[1],y[0],y[1])].append((d,x[2],y[2]))
    print(' KLKB1 interface residues',sorted(set((k[0],k[1]) for k in rp)))
    print(' Fab interface residues',sorted(set((k[2],k[3]) for k in rp)))
    print(' residue-pair minimum distances:')
    for k,vs in sorted(rp.items(),key=lambda kv:min(z[0] for z in kv[1]))[:50]:
      m=min(vs)
      print(f'  {m[0]:.2f} A KLKB1 {k[0]}:{k[1]} ({k[0]}{k[1]}) - Fab {k[2]}:{k[3]} ({k[2]}{k[3]}); atom {m[1]}-{m[2]}; n={len(vs)}')
