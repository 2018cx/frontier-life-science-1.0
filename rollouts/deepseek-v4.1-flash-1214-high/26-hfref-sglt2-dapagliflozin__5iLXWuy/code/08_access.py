import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
P=MMCIFParser(QUIET=True)
LIGS={'8HEZ':'LE6','7VSI':'7R3','7YNJ':'GYP','7YNK':None}
for rid,ligcode in LIGS.items():
 m=P.get_structure(rid,f'/app/analysis/data/{rid}.cif')[0];ch=m['A']; ca={r.id[1]:np.array(r['CA'].coord,float) for r in ch if r.id[0]==' ' and 'CA' in r}
 ids=sorted(ca);allca=np.array([ca[i] for i in ids]);center=allca.mean(0);term=np.mean([ca[i] for i in ids[:10]+ids[-10:]])
 inward=term-center;inward/=np.linalg.norm(inward);ext=-inward
 if ligcode:
  rs=[r for r in m.get_residues() if r.resname==ligcode]; lig=rs[0]; lc=np.mean([np.array(a.coord,float) for a in lig],axis=0)
 else: lc=center.copy()
 heavy=np.array([np.array(a.coord,float) for r in ch for a in r if r.id[0]==' ' and a.element!='H'])
 print(rid,'lig',ligcode,'n',len(heavy),'centroid zrel inward/ext',float((lc-center)@inward),float((lc-center)@ext),'termini vector norm',np.linalg.norm(term-center))
 for sign,name in [(ext,'extracellular'),(-ext,'intracellular')]:
  clear=[]
  for d in range(2,31,2):
   p=lc+sign*d;clear.append(float(np.sqrt(((heavy-p)**2).sum(1)).min()))
  print(name,'min clear at d=2..30',','.join(f'{x:.1f}' for x in clear),'min',min(clear))
