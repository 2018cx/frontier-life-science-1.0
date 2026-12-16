from Bio import PDB,SeqIO,Align
from scipy.spatial.distance import cdist
import numpy as np,gzip,xml.etree.ElementTree as ET
cow,human=[str(SeqIO.read(x+'.fa','fasta').seq) for x in ('cow','human')];align=Align.PairwiseAligner(scoring='blastp').align(cow,human)[0];mp={a+1:b+1 for a,b in align.indices.T if min(a,b)>=0};print('cow,human,aligned,identical',len(cow),len(human),len(mp),sum(cow[a-1]==human[b-1] for a,b in mp.items()))
def read(n,k):
 s=PDB.PDBParser(QUIET=True).get_structure(n,n+'.pdb')[0];out=[]
 for t in ET.parse(gzip.open(n+'.xml.gz')).iter('ModelledSubgroup'):
  if t.get('resname')==k:print(n,k,t.get('chain'),'RSCC',t.get('rscc'),'occup',t.get('avgoccu'))
 for ch in s:
  for r in ch:
   if r.resname!=k:continue
   atoms=list(r);xyz=np.array([a.coord for a in atoms]);mo=next(a for a in ch.get_atoms() if a.element=='MO');ds=cdist(xyz,[mo.coord]).flatten();ca={r.id[1]:r['CA'] for r in ch if r.id[0]==' ' and 'CA' in r and r.id[1]>=571};contacts=sorted(i for i in ca if cdist(xyz,[a.coord for a in ca[i].parent]).min()<4)
   print(n,ch.id,atoms[ds.argmin()].name,'Mo dist %.3f'%ds.min(),'contacts',[cow[i-1]+str(i)+'/'+human[mp[i]-1]+str(mp[i]) for i in contacts]);out.append((ca,xyz,mo.coord))
 return out
ox=read('3bdj','141')
for name,code in [('3eub','XAN'),('3nrz','HPA')]:
 for b,y,m in read(name,code):
  for a,x,l in ox:
   common=sorted(set(a)&set(b));sup=PDB.Superimposer();sup.set_atoms([a[i] for i in common],[b[i] for i in common]);r,t=sup.rotran;d=cdist(y@r+t,x);print(name,len(common),'CA rms %.3f Mo offset %.3f centroid %.3f min %.3f substrate atoms within 1.5A %d/%d'%(sup.rms,np.linalg.norm(m@r+t-l),np.linalg.norm((y@r+t).mean(0)-x.mean(0)),d.min(),sum(d.min(1)<1.5),len(y)))
