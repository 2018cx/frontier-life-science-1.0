from Bio.PDB import PDBParser
import numpy as np,json
p=PDBParser(QUIET=True); align=json.load(open('/app/analysis/results/struct_align.json'))
vdw={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'H':1.20,'P':1.80,'F':1.47,'CL':1.75,'BR':1.85}
def protein(pdb,ch='A'):
 s=p.get_structure('x',pdb)[0][ch];return [(r.resname,r.id[1],a.name,a.element,np.array(a.coord)) for r in s if r.id[0]==' ' for a in r if a.element!='H']
def ligand(pdb,resn,rn,ch='A'):
 s=p.get_structure('x',pdb)[0][ch];r=[x for x in s if x.id[1]==rn and x.resname==resn][0];return [(a.name,a.element,np.array(a.coord)) for a in r if a.element!='H']
def score(prot,lig):
 reps=[]
 for a,b,coords in lig:
  best=(999,None)
  for rn,ri,an,el,pc in prot:
   d=float(np.linalg.norm(coords-pc)); over=d/(vdw.get(a.upper(),1.7)+vdw.get(el.upper(),1.7))
   if d<best[0]:best=(d,(rn,ri,an,el,over))
  reps.append(best)
 return {'min_distance':min(x[0] for x in reps),'clashes_lt_2.2':sum(x[0]<2.2 for x in reps),'clashes_lt_2.5':sum(x[0]<2.5 for x in reps),'overlap_ratio_lt_0.70':sum(x[1][4]<0.70 for x in reps),'closest_contacts':sorted([(x[0],*x[1]) for x in reps])[:10]}
out={}
# experimental complexes
for pdb,resn,rn,rec in [('6WTO','3JW',1203,'/app/analysis/data/6WTO.pdb'),('4W9X','3JW',403,'/app/analysis/data/4W9X.pdb')]:
 out[pdb+'_experimental']=score(protein(rec),ligand(rec,resn,rn))
# transfer via refined structure alignment
aakprot=protein('/app/analysis/data/4WSQ.pdb')
for src,key,pdb,rn in [('6WTO','AAK1_JAK2','/app/analysis/data/6WTO.pdb',1203),('4W9X','AAK1_BMP2K','/app/analysis/data/4W9X.pdb',403)]:
 z=align[key];R=np.array(z['transform']['R']);t=np.array(z['transform']['t']);ll=ligand(pdb,'3JW',rn)
 moved=[(a,e,(c-t)@R) for a,e,c in ll]
 out[src+'_transferred_rigid']=score(aakprot,moved)
print(json.dumps(out,indent=2));open('/app/analysis/results/structural_transfer.json','w').write(json.dumps(out,indent=2))
