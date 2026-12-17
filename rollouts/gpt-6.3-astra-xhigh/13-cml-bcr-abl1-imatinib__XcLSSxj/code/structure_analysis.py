import gemmi, numpy as np
from scipy.spatial.distance import cdist

def atoms_for(chain, residue, exclude_h=True):
 return [a for r in chain for a in r if (not exclude_h or a.element.name not in ('H','D'))]
for pdb in ['2HYY','2GQG','1IEP']:
 s=gemmi.read_structure('analysis/data/'+pdb+'.pdb'); model=s[0]
 print('\n',pdb)
 for c in model:
  lig=[r for r in c if r.name in ('STI','1N1','DAS','BMS','PD5')]
  if not lig:continue
  for lr in lig:
   if lr.name!='STI':continue
   lat=[a for a in lr if a.element.name not in ('H','D')]
   la=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in lat])
   print('chain',c.name,'lig residue',lr.seqid.num,'lig heavy atoms',len(lat),'occ',set(a.occ for a in lat))
   dist=[]
   for r in c:
    if r==lr or r.name in ('HOH','CL'):continue
    ra=[a for a in r if a.element.name not in ('H','D')]
    if not ra:continue
    xyz=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in ra]); d=cdist(la,xyz).min()
    if d<4.2:dist.append((d,r.seqid.num,r.name))
   seen=[]
   for d,nm,rn in sorted(dist):
    if (n:= (nm,rn)) not in seen:seen.append(n);print(f'  {nm}{rn} {d:.2f} A')
  # report DFG residues coordinates for each structure
  print('DFG residues')
  for r in c:
   if r.seqid.num in range(370,390):
    print(r.seqid.num,r.name,'CA',r.find_atom('CA','\x00').pos if r.find_atom('CA','\x00') else '')
