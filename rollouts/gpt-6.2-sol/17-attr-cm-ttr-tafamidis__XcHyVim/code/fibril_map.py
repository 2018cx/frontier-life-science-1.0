from pathlib import Path
import numpy as np,gemmi
P=Path('/app/data/raw'); rng=np.random.default_rng(15361)
for id,em in [('8ade','EMD-15361'),('8pkg','EMD-17738'),('8e7d','EMD-26587')]:
 path=P/(em+'.map.gz');
 if not path.exists():continue
 m=gemmi.read_ccp4_map(str(path),setup=True);grid=m.grid; model=gemmi.read_structure(str(P/(id+'.cif')))[0];ch=model[len(model)//2]; ca=[a.pos for r in ch for a in r if a.name=='CA'];
 a=np.asarray(grid); mean,sd=a.mean(),a.std(); zs=lambda ps: np.array([(grid.interpolate_value(p)-mean)/sd for p in ps]); v=zs(ca); shifts=[]
 for s in rng.normal(size=(300,3)):
  s=s*3/np.linalg.norm(s); shifts.append(np.median(zs([p+gemmi.Position(*s) for p in ca])));
 print(id,em,'chain',ch.name,'CAs',len(v),'mean/sd',mean,sd,'median sigma',np.median(v),'shifted medians [5,50,95]',np.quantile(shifts,[.05,.5,.95]),'all markers ca >1 sigma',sum(v>1));
 for r in ch:
  if r.seqid.num in [24,84,122]:print(' residue',r.seqid.num,r.name,[(a.name,round(float(zs([a.pos])[0]),2)) for a in r]);
