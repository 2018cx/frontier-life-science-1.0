from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
import json,re,os
out=[]
# pubchem mols
for cid in ['134821691','138713709']:
 m=Chem.MolFromMolFile(f'/app/data/raw/pubchem/{cid}.sdf',removeHs=False)
 mh=Chem.RemoveHs(m)
 out.append({'source':f'PubChem CID {cid}','atoms_total':m.GetNumAtoms(),'heavy_atoms':mh.GetNumHeavyAtoms(),'formula':rdMolDescriptors.CalcMolFormula(mh),'mw':Descriptors.MolWt(mh),'canonical_smiles':Chem.MolToSmiles(mh,isomericSmiles=True),'inchi':Chem.MolToInchi(mh),'inchikey':Chem.MolToInchiKey(mh),'isotope_atoms':sum(1 for a in m.GetAtoms() if a.GetIsotope())})
# PDB chem comp descriptor / formula
for cid in ['LB7','LB4','LAJ']:
 d=json.load(open(f'/app/analysis/{cid}_{cid}'))
 desc=[x for x in d['pdbx_chem_comp_descriptor'] if x['type']=='SMILES_CANONICAL'][0]['descriptor']
 m=Chem.MolFromSmiles(desc)
 out.append({'source':f'PDB chem comp {cid}','atoms_total':None,'heavy_atoms':m.GetNumHeavyAtoms(),'formula':rdMolDescriptors.CalcMolFormula(m),'mw':Descriptors.MolWt(m),'canonical_smiles':Chem.MolToSmiles(m,isomericSmiles=True),'inchi':Chem.MolToInchi(m),'inchikey':Chem.MolToInchiKey(m),'isotope_atoms':sum(1 for a in m.GetAtoms() if a.GetIsotope())})
import pandas as pd
pd.DataFrame(out).to_csv('/app/analysis/tables/chemical_identity_comparison.csv',index=False);print(pd.DataFrame(out).to_string(index=False))
# graph equivalence parent vs PDB
p=Chem.MolFromMolFile('/app/data/raw/pubchem/138713709.sdf',removeHs=True);l=Chem.MolFromSmiles([x for x in json.load(open('/app/analysis/LB7_LB7'))['pdbx_chem_comp_descriptor'] if x['type']=='SMILES_CANONICAL'][0]['descriptor'])
print('parent vs LB7 canonical smiles equal',Chem.MolToSmiles(p)==Chem.MolToSmiles(l),'substruct both',p.HasSubstructMatch(l),l.HasSubstructMatch(p),'num atoms',p.GetNumAtoms(),l.GetNumAtoms())
