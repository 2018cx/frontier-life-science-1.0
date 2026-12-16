import numpy as np, json
cases=[('4P6G','4P6G_chainA_prepared.pdb','4P6G_riluzole.pdbqt'),('2HHN','2HHN_chainB_prepared.pdb','2HHN_riluzole.pdbqt'),('6YYO','6YYO_from_cif_chainA_prepared.pdb','6YYO_riluzole.pdbqt')]
def atoms(path,first_model=True):
 out=[]
 for l in open(path):
  if first_model and l.startswith('ENDMDL'): break
  if l.startswith(('ATOM','HETATM')):
   name=l[12:16].strip(); res=l[17:20].strip(); chain=l[21]; resseq=int(l[22:26]); xyz=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])]); out.append((name,res,chain,resseq,xyz))
 return out
rows=[]
for tag,rec,lig in cases:
 r=atoms('/app/analysis/structures/'+rec,False); l=atoms('/app/analysis/docking/poses/'+lig)
 heavy=[a for a in l if not a[0].startswith('H')]
 for res,resseq,atom in [('CYS',25,'SG'),('HIS',164,'NE2'),('ASN',184,'OD1'),('ASN',184,'ND2')]:
  target=[a[4] for a in r if a[1]==res and a[3]==resseq and a[0]==atom]
  if not target: continue
  d=min(np.linalg.norm(a[4]-target[0]) for a in heavy)
  rows.append({'structure':tag,'ligand':'riluzole_top_pose','residue':f'{res}{resseq}','receptor_atom':atom,'min_heavy_atom_distance_A':d})
print(json.dumps(rows,indent=1))
json.dump(rows,open('/app/analysis/results/riluzole_pose_catalytic_distances.json','w'),indent=1)
