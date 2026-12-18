from pathlib import Path
import json
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
root=Path('/app/analysis')
for f in ['data/cad/CAD_UKBIOBANK.gz','data/cad/CAD_UKBIOBANK_redownload.gz']:
 print(f,(root/f).stat().st_size)
print('redownload is incomplete and excluded; full original is gzip-tested')
print('GRCh37 ACLY Ensembl',json.load(open(root/'data/ACLY_GRCh37_Ensembl.json')))
for x in root.glob('data/pdb/search*'):
 print(x.name,json.load(open(x))['response'])
for label,ident in [('parent','parent'),('CoA','coa')]:
 mol=Chem.MolFromMolBlock(open(root/f'data/pubchem/{ident}_2d.sdf').read(),removeHs=False)
 print(label,rdMolDescriptors.CalcMolFormula(mol),'heavy atoms',mol.GetNumHeavyAtoms(),'total atoms',mol.GetNumAtoms(onlyExplicit=False),'conformers',len(mol.GetConformers()),'3D',mol.GetConformer().Is3D())
