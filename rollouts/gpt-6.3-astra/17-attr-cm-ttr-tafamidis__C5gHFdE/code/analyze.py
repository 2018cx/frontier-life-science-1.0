import gemmi, numpy as np
from scipy.spatial.distance import cdist
for fn in ['3TCT.cif','6SDZ.cif','8ADE.cif']:
 s=gemmi.read_structure(fn);m=s[0]
 print('\nFILE',fn)
 if fn=='3TCT.cif':
  ligands=[]
  prots=[]
  for c in m:
   for r in c:
    ats=[a for a in r if a.element.name not in ('H','D')]
    if r.name=='3MI':ligands.extend((c.name,r,a) for a in ats)
    elif r.name not in ('HOH',):prots.extend((c.name,r,a) for a in ats)
  print('ligand atom occurrences',len(ligands))
  for ch in sorted(set(x[0] for x in ligands)):
   la=[x for x in ligands if x[0]==ch]; xyz=np.array([[x[2].pos.x,x[2].pos.y,x[2].pos.z] for x in la]);
   pa=[x for x in prots if x[0]==ch]; pxyz=np.array([[x[2].pos.x,x[2].pos.y,x[2].pos.z] for x in pa]);D=cdist(xyz,pxyz); ix=np.where(D<4.0)
   res=sorted(set((pa[j][0],pa[j][1].seqid.num,pa[j][1].name,round(float(D[i,j]),2)) for i,j in zip(*ix)))
   print('chain',ch,'contacts<4A',len(ix[0]),'residues',res)
 else:
  for c in m:
   rs=[r for r in c if r.entity_type==gemmi.EntityType.Polymer]
   if not rs:continue
   ats=[a for r in rs for a in r if a.element.name not in ('H','D')]
   coords=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in ats])
   print('chain',c.name,'residues',len(rs),'heavyatoms',len(ats),'xyzrange',np.ptp(coords,axis=0).round(1))
