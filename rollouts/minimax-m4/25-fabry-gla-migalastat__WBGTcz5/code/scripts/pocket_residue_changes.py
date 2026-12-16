#!/usr/bin/env python3
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.Superimposer import Superimposer
import numpy as np,pandas as pd,copy
parser=MMCIFParser(QUIET=True); OUT='/app/analysis/results'
POCKET=[47,92,93,134,142,168,170,203,207,227,231]
def load(e): return parser.get_structure(e,f'/app/analysis/raw/rcsb_cif/{e}.cif')[0]
def resmap(ch): return {r.id[1]:r for r in ch if r.id[0]==' '}
def atom(a,name): return a[name] if name in a else None
rows=[]
for mob,ref in [('3S5Y','3HG2'),('3TV8','3HG2'),('3GXN','3HG2')]:
 for cid in ['A','B']:
  m=copy.deepcopy(load(mob)); r=copy.deepcopy(load(ref)); mr=resmap(m[cid]); rr=resmap(r[cid])
  ma=[];ra=[]
  for i in sorted(set(mr)&set(rr)):
   a=atom(mr[i],'CA'); b=atom(rr[i],'CA')
   if a is not None and b is not None: ma.append(a);ra.append(b)
  s=Superimposer();s.set_atoms(ra,ma);s.apply(m.get_atoms())
  for i in POCKET:
   if i not in mr or i not in rr: continue
   ca=atom(mr[i],'CA'); cb=atom(rr[i],'CA')
   x=[];y=[]
   for an in sorted(set(a.name for a in mr[i] if a.element!='H')&set(a.name for a in rr[i] if a.element!='H')):
    if an in ('N','CA','C','O'): continue
    a=atom(mr[i],an);b=atom(rr[i],an)
    if a is None or b is None or a.get_altloc() not in (' ','A') or b.get_altloc() not in (' ','A'): continue
    x.append(a.coord);y.append(b.coord)
   sc=float(np.sqrt(np.mean(np.sum((np.array(x)-np.array(y))**2,axis=1)))) if x else np.nan
   rows.append(dict(mobile=mob,reference=ref,chain=cid,residue=i,mobile_resname=mr[i].resname,reference_resname=rr[i].resname,
                    CA_displacement_A=float(np.linalg.norm(ca.coord-cb.coord)),sidechain_rmsd_A=sc,n_sidechain_atoms=len(x)))
df=pd.DataFrame(rows);df.to_csv(f'{OUT}/pocket_residue_changes.tsv',sep='\t',index=False)
print(df.to_string(index=False))
print('\nLargest side-chain changes')
print(df.sort_values('sidechain_rmsd_A',ascending=False).head(20).to_string(index=False))
