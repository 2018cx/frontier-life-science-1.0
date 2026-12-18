import json
from pathlib import Path
from collections import defaultdict
from Bio.PDB import PDBParser,ShrakeRupley,NeighborSearch
from Bio.PDB import Model
from Bio.PDB.Structure import Structure
import numpy as np
from scipy.spatial import cKDTree
p='/app/data/pdb/1N8Z.pdb';m=PDBParser(QUIET=True).get_structure('1N8Z',p)[0]
print('CHAINS',[(c.id,len([r for r in c if r.id[0]==' '])) for c in m])
protein={c.id:[r for r in c if r.id[0]==' '] for c in m}
def atoms(chid):return [a for r in protein[chid] for a in r if a.element!='H']
def dist_contact(x,y,cutoff=4.5):
 a1=atoms(x);a2=atoms(y);idx=cKDTree(np.array([a.coord for a in a2])).query_ball_point(np.array([a.coord for a in a1]),cutoff)
 aa=[];bb=[];dist=[];pairs=[]
 for i,js in enumerate(idx):
  aa += [a1[i].parent.id[1] for j in js]; dist += [float(np.linalg.norm(a1[i].coord-a2[j].coord)) for j in js]
  bb += [a2[j].parent.id[1] for j in js];pairs += [(a1[i].id,a1[i].parent.id[1],a2[j].id,a2[j].parent.id[1],dist[-1]) for j in js]
 return {'atomic_contacts':len(aa),'antibody_residues':sorted(set(aa)),'receptor_residues':sorted(set(bb)),'min_A':min(dist),'retained_within_3.5A':sum(d<=3.5 for d in dist),'atom_pairs':pairs}
records={};union={'A':set(),'B':set(),'C':set()}
for c in 'AB':
 r=dist_contact(c,'C');records['CONTACT_'+c+'_C']={k:v for k,v in r.items() if k!='atom_pairs'}
 union[c].update(r['antibody_residues']);union['C'].update(r['receptor_residues'])
 print('CONTACT',c,'C',records['CONTACT_'+c+'_C'])
 print('EPITOPE',c,[(i,m['C'][i].resname) for i in sorted(r['receptor_residues'])])
 print('PARATOPE',c,[(i,m[c][i].resname) for i in sorted(r['antibody_residues'])])
r=dist_contact('C','C',0)
# Copy atomic hierarchy into proper chain parents for SASA isolation vs complex.
def copy_complex(chids):
 w=Structure('isolated');model=Model.Model(0);w.add(model)
 for chid in chids:model.add(m[chid].copy())
 return w
sr=ShrakeRupley(probe_radius=1.4,n_points=300)
buried={}
for target,partners in [('C','AB'),('A','C'),('B','C')]:
 iso=copy_complex(target);complexed=copy_complex(list(target)+list(partners));sr.compute(iso,level='A');sr.compute(complexed,level='A')
 ia={(a.parent.parent.id,a.parent.id,a.id):a.sasa for a in iso.get_atoms() if a.element!='H' and a.parent.id[0]==' '}
 ca={(a.parent.parent.id,a.parent.id,a.id):a.sasa for a in complexed.get_atoms() if a.element!='H' and a.parent.id[0]==' ' and a.parent.parent.id==target}
 residues=defaultdict(float)
 for k,a in ia.items():
  d=a-ca.get(k,a)
  if d>0:residues[(k[0],k[1][1])]+=d
 records['BURIED_'+target+'_BY_'+partners]={'A2':sum(residues.values()),'n_res_gt1':sum(v>1 for v in residues.values()),'residues':{str(k[1]):v for k,v in residues.items() if v>1}}
 print('BURIED',target,'BY',partners,'area_A2',sum(residues.values()),'residues_gt1',sum(v>1 for v in residues.values()))
 print('BURIED_RESIDUES',target,[(k[1],m[target][k[1]].resname,v) for k,v in sorted(residues.items()) if v>1])
print('UNION_CONTACTS_antibody',len(union['A']|union['B']),'HER2',len(union['C']))
print('RECORDS',json.dumps({k:v for k,v in records.items() if k.startswith('CONTACT')},default=lambda x:float(x) if isinstance(x,np.floating) else x))
Path('/app/analysis/structure_metrics.json').write_text(json.dumps(records,indent=2,default=lambda x:float(x)))
