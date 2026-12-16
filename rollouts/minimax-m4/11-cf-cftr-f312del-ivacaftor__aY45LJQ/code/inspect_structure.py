from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path
import numpy as np
p=Path('/app/analysis/8EIQ.cif')
parser=MMCIFParser(QUIET=True)
s=parser.get_structure('8EIQ',str(p))
for model in s:
 print('model',model.id)
 for chain in model:
  res=list(chain.get_residues())
  poly=[r for r in res if r.id[0]==' ']
  het=[r for r in res if r.id[0]!=' ']
  print('chain',chain.id,'poly',len(poly),'het',[(r.resname,r.id) for r in het])
  if poly:
   print('  first',poly[0].id,poly[0].resname,'last',poly[-1].id,poly[-1].resname)
   for pos in [306,307,308,309,310,311,312,313,314,315,316,317,318,319,320,507,508,509,510,1369,1370,1371]:
    hits=[r for r in poly if r.id[1]==pos]
    print('  ',pos,[(r.id,r.resname,len(r)) for r in hits])
# contacts to VX7
model=s[0]
lig=None
for chain in model:
 for r in chain:
  if r.resname=='VX7': lig=r
print('ligand',lig.full_id,len(lig))
lig_atoms=list(lig.get_atoms())
contacts=[]
for chain in model:
 for r in chain:
  if r is lig: continue
  if r.id[0]!=' ': continue
  for a in r.get_atoms():
   for la in lig_atoms:
    d=np.linalg.norm(a.coord-la.coord)
    if d<=5.0:
     contacts.append((d,chain.id,r.resname,r.id[1],a.name,la.name))
contacts=sorted(contacts)
print('contacts <=5A unique residue/lig atom')
for x in contacts: print(*x)
print('unique residues',sorted(set((x[1],x[2],x[3]) for x in contacts), key=lambda z:(z[0],z[2])))
# minimum heavy-atom distance to each residue 306-320
print('min distances residues 300-325')
for chain in model:
 for r in chain:
  if r.id[0]==' ' and 300<=r.id[1]<=325:
   d=min(np.linalg.norm(a.coord-la.coord) for a in r.get_atoms() for la in lig_atoms)
   print(chain.id,r.resname,r.id[1],round(float(d),3))
