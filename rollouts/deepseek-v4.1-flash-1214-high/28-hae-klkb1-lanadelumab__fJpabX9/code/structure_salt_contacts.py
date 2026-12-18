from Bio.PDB import PDBParser
import gzip, numpy as np
p=PDBParser(QUIET=True)
with gzip.open('/app/data/raw/structures/4OGY.pdb.gz','rt') as f:s=p.get_structure('x',f)[0]
acid={'ASP':{'OD1','OD2'},'GLU':{'OE1','OE2'}}
base={'ARG':{'NH1','NH2','NE'},'LYS':{'NZ'},'HIS':{'ND1','NE2'}}
hits={}
for k in ['A','B']:
 for h in ['H','L','M','N']:
  for rk in s[k]:
   if rk.id[0]!=' ':continue
   for rf in s[h]:
    if rf.id[0]!=' ':continue
    for ak in rk:
     if ak.altloc not in (' ','A'):continue
     for af in rf:
      if af.altloc not in (' ','A'):continue
      charged=(rk.resname in acid and ak.name in acid[rk.resname] and rf.resname in base and af.name in base[rf.resname]) or (rk.resname in base and ak.name in base[rk.resname] and rf.resname in acid and af.name in acid[rf.resname])
      if charged:
       d=float(np.linalg.norm(ak.coord-af.coord))
       if d<=4.0:
        key=(k,rk.id[1],rk.resname,h,rf.id[1],rf.resname)
        hits[key]=min(hits.get(key,99),d)
print('charged residue pairs <=4.0 A:',len(hits))
for key,d in sorted(hits.items(),key=lambda x:x[1]):print(round(d,2),key)
