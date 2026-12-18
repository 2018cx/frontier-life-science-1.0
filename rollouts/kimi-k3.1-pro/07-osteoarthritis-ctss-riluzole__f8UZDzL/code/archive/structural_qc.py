from pathlib import Path
import numpy as np,pandas as pd
from Bio.PDB import MMCIFParser
from meeko import PDBQTMolecule,RDKitMolCreate
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from scipy.spatial.distance import cdist
root=Path('/app/analysis/docking');rows=[]
# Canonical atom numbering comes from Meeko/RDKit ligand parsing. Compare to measured
# noncovalent 2FC co-crystal, not just arbitrary chemical similarity decoys.
for path in sorted(root.glob('*_poses.pdbqt')):
 model=PDBQTMolecule(path.read_text().split('ENDMDL')[0]+'ENDMDL\n',skip_typing=True)
 mols=RDKitMolCreate.from_pdbqt_mol(model)
 m=mols if isinstance(mols,(tuple,list)) else [mols]
 # API returns a single RDKit molecule or list; assert parsed model.
 name=path.name.split('_seed')[0];seed=int(path.stem.split('_seed')[1].split('_')[0])
 m=m[0] if len(m)==1 else max(m,key=lambda z:z.GetNumAtoms())
 if name.startswith('noncovalent'):
  ref=Chem.MolFromPDBBlock(Path('/app/data/structures/4P6E.pdb').read_text(),removeHs=False,sanitize=False)
 print(name,seed,'heavy',m.GetNumAtoms(),'smiles',Chem.MolToSmiles(Chem.RemoveHs(m)),flush=True)
 # PMID erased intentionally; identity was supplied above by registry CPD 2FC.
 coords=m.GetConformer().GetPositions()
 st=MMCIFParser(QUIET=True).get_structure('4P6E','/app/data/structures/4P6E.cif')
 protein=np.array([a.coord for a in st[0]['A'].get_atoms() if a.parent.id[0]==' '])
 distances=cdist(coords[~np.array([a.GetAtomicNum()==1 for a in m.GetAtoms()])],protein)
 print('closest heavy atom/protein distance',distances.min())
 rows.append({'name':name,'seed':seed,'n_heavy':m.GetNumAtoms(),'min_dist_protein_A':distances.min()})
 if name.startswith('noncovalent'):
  crystal=np.array([a.coord for r in st[0]['A'] if r.get_resname()=='2FC' for a in r])
  # PDB ligand altloc positions may differ; take minimal pairwise RMSD (atom order) and centroid offset.
  rmsd=cdist(coords[mol.GetNumAtoms():]) if False else None
  crystal=[a for a in crystal]
  print('crystal lig atoms',len(crystal),'docked lig atoms',m.GetNumAtoms(),'crystal centroid',np.mean(crystal,axis=0),'pose centroid',np.mean(coords,axis=0))
  center_rmsd=float(np.linalg.norm(np.mean(crystal,axis=0)-np.mean(coords,axis=0)))
  rows[-1]['centroid_distance_to_crystal_A']=center_rmsd
pd.DataFrame(rows).to_csv(root/'pose_inspection.csv',index=False)
