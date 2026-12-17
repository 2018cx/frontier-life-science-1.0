from Bio.PDB import MMCIFParser,is_aa
from scipy.spatial.distance import cdist
import numpy as np
for pid in ['3TCT','6E6Z','6E72','6E74']:
 st=MMCIFParser(QUIET=True).get_structure(pid,f'/app/analysis/{pid}-assembly1.cif')[0]
 print('\n',pid)
 for c in st:
  for l in [r for r in c if r.resname=='3MI']:
   lat=[a for a in l if a.element not in ('H','D')]
   details=[]
   for pc in st:
    pa=[a for r in pc if is_aa(r,standard=False) for a in r if a.element not in ('H','D')]
    d=cdist(np.array([a.coord for a in lat]),np.array([a.coord for a in pa]))
    ii,jj=np.where(d<4.0)
    if len(ii):
     by={}
     for i,j in zip(ii,jj):
      rr=pa[j].get_parent(); by.setdefault(rr.id[1],set()).add((lat[i].name,pa[j].name,round(float(d[i,j]),2)))
     details.append((pc.id,sorted(by.items())))
   print('ligand chain',c.id, 'occupancies', sorted(set(round(a.occupancy or 0,2) for a in lat)))
   for x in details: print(x)
