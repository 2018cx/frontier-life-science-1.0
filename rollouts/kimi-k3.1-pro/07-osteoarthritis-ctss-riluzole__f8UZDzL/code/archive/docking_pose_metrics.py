from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from meeko import PDBQTMolecule,RDKitMolCreate
from Bio.PDB import MMCIFParser
root=Path('/app/analysis/docking')
ref=Chem.MolFromMolFile('/app/data/structures/2FC_crystal.sdf',removeHs=False)
ref=Chem.RemoveHs(ref)
st=MMCIFParser(QUIET=True).get_structure('4P6E','/app/data/structures/4P6E.cif')
cat={'Cys25':np.array(st[0]['A'][25]['SG'].coord),'His164':np.array(st[0]['A'][164]['NE2'].coord)}
receptor_p=np.array([a.coord for a in st[0]['A'].get_atoms() if a.parent.id[0]==' '])
rows=[]
for p in sorted(root.glob('*_poses.pdbqt')):
 name=p.name.split('_seed')[0];seed=int(p.stem.split('_seed')[1].split('_')[0])
 text=p.read_text()
 parts=[m for m in text.split('MODEL ')[1:] if m.strip()] if False else [m for m in text.split('MODEL ')[1:] if m.strip()]
 for i,part in enumerate(parts):
  block='MODEL '+part.split('ENDMDL')[0]+'ENDMDL\n'
  mol=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(block,skip_typing=True))[0]
  heavy=Chem.RemoveHs(mol)
  coords=heavy.GetConformer().GetPositions()
  row={'name':name,'seed':seed,'pose':i,'rmsd_to_crystal_A':rdMolAlign.GetBestRMS(heavy,ref) if name.startswith('noncovalent') else np.nan,
       'centroid_dist_cys_His_midpoint_A':np.linalg.norm(coords.mean(axis=0)-np.mean(list(cat.values()),axis=0))}
  # minimum requested atom contact and near Cys sulfur within generated pose
  for k,c in cat.items():
   d=((coords-c)**2).sum(axis=1)
   row['nearest_heavy_atom_to_'+k+'_A']=np.sqrt(d.min())
   row['n_heavy_within_5A_'+k]=sum(np.sqrt(d)<5)
  rows.append(row)
  if i==0 and seed==4599:Chem.MolToMolFile(heavy,str(root/f'{name}_best_heavy.sdf'))
 out=pd.DataFrame(rows);out.to_csv(root/'pose_metrics.csv',index=False)
 print('Wrote',len(out),'poses')
 print(out[out.pose==0].to_string(index=False))
 print('Positive-control crystal RMSD:',out[out.name.str.startswith('noncovalent')][['seed','pose','rmsd_to_crystal_A']].to_string(index=False))
 print('Mean rms inter-molecular distance check best riluzole root centroid',out[out.name=='riluzole']['centroid_dist_cys_His_midpoint_A'].describe())
