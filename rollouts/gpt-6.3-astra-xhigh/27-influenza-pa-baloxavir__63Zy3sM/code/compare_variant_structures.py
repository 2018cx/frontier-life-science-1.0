from pathlib import Path
import gemmi, numpy as np, csv
from scipy.spatial.distance import cdist
ROOT=Path('/app'); out=ROOT/'analysis/tables'; out.mkdir(parents=True,exist_ok=True)
def chain_data(pdb,chain):
 s=gemmi.read_structure(str(ROOT/'data'/f'{pdb}.cif')); m=s[0]; c=m[chain]
 residues={r.seqid.num:r for r in c if r.entity_type==gemmi.EntityType.Polymer}
 ligand=next(r for r in c if r.name=='E4Z')
 atoms={a.name:a for a in ligand if a.element.name not in ('H','D')}
 return residues,atoms
pairs=[('6FS6','6FS7'),('6FS8','6FS9')]
rows=[]
for wt,mut in pairs:
 r1,l1=chain_data(wt,'A');r2,l2=chain_data(mut,'A')
 # common backbone CA coordinates in resolved PA residues 10-160
 pos=sorted(p for p in set(r1)&set(r2) if 10<=p<=160 and r1[p].find_atom('CA','\0') and r2[p].find_atom('CA','\0'))
 x=np.array([[r1[p].find_atom('CA','\0').pos.x,r1[p].find_atom('CA','\0').pos.y,r1[p].find_atom('CA','\0').pos.z] for p in pos])
 y=np.array([[r2[p].find_atom('CA','\0').pos.x,r2[p].find_atom('CA','\0').pos.y,r2[p].find_atom('CA','\0').pos.z] for p in pos])
 # rotate x onto y using row-vector convention
 xc=x.mean(axis=0);yc=y.mean(axis=0);u,sv,vt=np.linalg.svd((x-xc).T@(y-yc));d=np.linalg.det(u@vt);rot=u@np.diag([1,1,d])@vt
 xr=(x-xc)@rot+yc
 rms=float(np.sqrt(np.mean(np.sum((xr-y)**2,axis=1))))
 names=sorted(set(l1)&set(l2)); lx=np.array([[l1[n].pos.x,l1[n].pos.y,l1[n].pos.z] for n in names]);ly=np.array([[l2[n].pos.x,l2[n].pos.y,l2[n].pos.z] for n in names]); lxr=(lx-xc)@rot+yc
 lrms=float(np.sqrt(np.mean(np.sum((lxr-ly)**2,axis=1))))
 # key ligand-heavy atom distances to Mn and pocket residues, measured independently in each coordinate set
 def min_dist(atom_map,resmap,position):
  if position not in resmap:return None
  rr=resmap[position]; aa=[a for a in rr if a.element.name not in ('H','D')]
  pts=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in aa]); vals=[]
  for name,a in atom_map.items():
   p=np.array([a.pos.x,a.pos.y,a.pos.z]); ds=np.linalg.norm(pts-p,axis=1)
   i=int(ds.argmin());vals.append((float(ds[i]),name,aa[i].name))
  return min(vals)
 metal_dist=[]
 for pdb in [wt,mut]:
  s=gemmi.read_structure(str(ROOT/'data'/f'{pdb}.cif')); c=s[0]['A']; lig=next(r for r in c if r.name=='E4Z'); metals=[a for r in c for a in r if r.name=='MN' and a.element.name=='Mn']
  oxy=[a for a in lig if a.element.name=='O']
  md=min(float(np.linalg.norm(np.array([a.pos.x,a.pos.y,a.pos.z])-np.array([m.pos.x,m.pos.y,m.pos.z]))) for a in oxy for m in metals)
  metal_dist.append(md)
 wt38=min_dist(l1,r1,38); mut38=min_dist(l2,r2,38)
 row={'wt':wt,'mutant':mut,'n_common_ca_10_160':len(pos),'backbone_ca_rmsd_a':rms,'ligand_heavy_atom_rmsd_after_ca_superposition_a':lrms,'wt_res38':r1[38].name,'mut_res38':r2[38].name,'wt_nearest_ligand_to_38_a':wt38[0],'wt_ligand_atom_nearest_38':wt38[1],'wt_res38_atom':wt38[2],'mut_nearest_ligand_to_38_a':mut38[0],'mut_ligand_atom_nearest_38':mut38[1],'mut_res38_atom':mut38[2],'minimum_ligand_oxygen_to_nearest_mn_a_wt':metal_dist[0],'minimum_ligand_oxygen_to_nearest_mn_a_mut':metal_dist[1]}
 print(row); rows.append(row)
with open(out/'variant_structure_comparison.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
