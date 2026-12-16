import numpy as np,json
cases=[('4P6G','4P6G_chainA_prepared.pdb','4P6G_2FZ_redock.pdbqt'),('2HHN','2HHN_chainB_prepared.pdb','2HHN_GNQ_redock.pdbqt'),('6YYO','6YYO_from_cif_chainA_prepared.pdb','6YYO_Q1K_redock.pdbqt')]
def atoms(path,first_model=True):
 out=[]
 for l in open(path):
  if first_model and l.startswith('ENDMDL'):break
  if l.startswith(('ATOM','HETATM')):out.append((l[12:16].strip(),l[17:20].strip(),l[21],int(l[22:26]),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
 return out
rows=[]
for tag,rec,lig in cases:
 r=atoms('/app/analysis/structures/'+rec,False); l=[a for a in atoms('/app/analysis/docking/poses/'+lig) if not a[0].startswith('H')]
 for res,num,atom in [('CYS',25,'SG'),('HIS',164,'NE2'),('ASN',184,'OD1')]:
  t=[a[4] for a in r if a[1]==res and a[3]==num and a[0]==atom][0]
  rows.append({'structure':tag,'ligand':lig.split('_')[1],'residue':f'{res}{num}','atom':atom,'min_distance_A':min(np.linalg.norm(a[4]-t) for a in l)})
print(json.dumps(rows,indent=1)); json.dump(rows,open('/app/analysis/results/cocrystal_catalytic_distances.json','w'),indent=1)
