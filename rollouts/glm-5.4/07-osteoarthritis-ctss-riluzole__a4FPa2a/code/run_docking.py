from vina import Vina
from pathlib import Path
import numpy as np,pandas as pd,json,re
out=Path('/app/analysis/docking')
center=np.load(out/'active_center.npy')
# Same search volume and scoring function for the measured ligand and riluzole.
def parse_pdbqt(path):
 atoms=[]
 for l in open(path):
  if l.startswith(('ATOM','HETATM')):
   element=re.findall(r'[A-Za-z]+',l[77:79].strip() or l[12:16].strip())[0]
   atoms.append({'name':l[12:16].strip(),'element':element.upper(),'xyz':np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])})
 return atoms
def rmsd(a,b):
 a=[x for x in a if x['element']!='H'];b=[x for x in b if x['element']!='H']
 assert len(a)==len(b),(len(a),len(b))
 names_a=[x['name'] for x in a];names_b=[x['name'] for x in b]
 assert names_a==names_b,(names_a,names_b)
 return float(np.sqrt(np.mean([(x['xyz']-y['xyz'])**2 for x,y in zip(a,b)])))
def run(ligand,seed=20261214,exhaust=32,modes=20):
 v=Vina(sf_name='vina',cpu=1,seed=seed,verbosity=0)
 v.set_receptor(str(out/'receptor.pdbqt'))
 v.set_ligand_from_file(str(out/f'{ligand}.pdbqt'))
 v.compute_vina_maps(center=center.tolist(),box_size=[24,24,24])
 v.dock(exhaustiveness=exhaust,n_poses=modes)
 prefix=out/f'{ligand}_seed{seed}'
 v.write_pose(str(prefix)+'.pdbqt',overwrite=True)
 e=v.energies(n_poses=modes)
 df=pd.DataFrame(e,columns=['total','inter','intra','torsional','intra_best'][:e.shape[1]])
 df.insert(0,'pose',range(1,len(df)+1));df.to_csv(str(prefix)+'.csv',index=False)
 return df
for lig in ['GNQ_crystal','riluzole']:
 df=run(lig,exhaust=8 if lig=='GNQ_crystal' else 32,modes=5 if lig=='GNQ_crystal' else 20)
 print(lig,df.to_string(index=False))
 if lig=='GNQ_crystal':print('CRYSTAL HEAVY-ATOM RMSD',rmsd(parse_pdbqt(out/'GNQ_crystal.pdbqt'),parse_pdbqt(out/'GNQ_crystal_seed20261214.pdbqt')))
# Independent-seed sensitivity for the top riluzole score.
rows=[]
for seed in [17,29,43,71]:
 df=run('riluzole',seed=seed,exhaust=16,modes=5)
 rows.append({'seed':seed,'top_affinity':df.loc[0,'total'],'best_of5':df.total.min()})
pd.DataFrame(rows).to_csv(out/'riluzole_seed_sensitivity.csv',index=False)
print('SEED SENSITIVITY\n',pd.DataFrame(rows).to_string(index=False))
