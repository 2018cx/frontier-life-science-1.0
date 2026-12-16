import gzip,tempfile,os,math
from Bio.PDB import MMCIFParser
p='/app/data/raw/pdb_3BDJ.cif.gz';tmp='/tmp/3BDJ.cif'
open(tmp,'wb').write(gzip.open(p,'rb').read())
s=MMCIFParser(QUIET=True).get_structure('3BDJ',tmp)
lig=[];mo=[];prot=[]
for ch in s[0]:
 for r in ch:
  het=r.id[0]!=' '
  if r.resname=='141':lig += list(r.get_atoms())
  if r.resname=='EAK':
   mo += [a for a in r if a.name.strip()=='MO1']
  if not het:prot += [(ch.id,r.id[1],r.resname,a) for a in r]
print('oxypurinol atoms',len(lig),'Mo atoms',len(mo))
near=[]
for a in lig:
 for m in mo:near.append((a-m,a.name,m.name,m.parent.parent.id,m.parent.id[1]))
print('shortest ligand-Mo coordination',sorted(near)[0])
contacts=[]
for a in lig:
 for ci,ri,rn,b in prot:
  d=a-b
  if d<6:contacts.append((d,ci,ri,rn,a.name,b.name))
for x in sorted(contacts)[:15]:print('protein contact',x)
