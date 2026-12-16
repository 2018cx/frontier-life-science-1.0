import json
from rdkit import Chem
from rdkit.Chem import inchi,rdMolDescriptors
paths={'RCSB_LB7':'/app/analysis/data/LB7_ideal.sdf','PubChem_deucravacitinib_CID_134821691':'/app/analysis/data/deucravacitinib_pubchem_2d.sdf'}
out={};mols={}
for k,p in paths.items():
 m=Chem.MolFromMolFile(p,removeHs=False,sanitize=True);mols[k]=m
 x=Chem.Mol(m)
 for a in x.GetAtoms():a.SetIsotope(0)
 x=Chem.RemoveHs(x)
 out[k]={'atoms':m.GetNumAtoms(),'heavy_atoms':m.GetNumHeavyAtoms(),'formula':rdMolDescriptors.CalcMolFormula(m),
         'isomeric_smiles':Chem.MolToSmiles(Chem.RemoveHs(m),isomericSmiles=True),
         'isotope_stripped_smiles':Chem.MolToSmiles(x,isomericSmiles=True),
         'isotope_stripped_inchikey':inchi.MolToInchiKey(x)}
a=mols['RCSB_LB7'];b=mols['PubChem_deucravacitinib_CID_134821691']
out['comparison']={}
out['comparison']['deuterium_atoms_in_pubchem']=sum(at.GetIsotope()==2 for at in b.GetAtoms())
out['comparison']['deuterium_atoms_in_LB7']=sum(at.GetIsotope()==2 for at in a.GetAtoms())
for m in (a,b):
 for at in m.GetAtoms():at.SetIsotope(0)
a=Chem.RemoveHs(a);b=Chem.RemoveHs(b)
out['comparison'].update({'same_canonical_smiles_after_isotope_stripping':Chem.MolToSmiles(a)==Chem.MolToSmiles(b),
 'same_inchikey_after_isotope_stripping':inchi.MolToInchiKey(a)==inchi.MolToInchiKey(b),
 'mutual_substructure':bool(a.HasSubstructMatch(b) and b.HasSubstructMatch(a)),
 })
json.dump(out,open('/app/analysis/results/chemical_identity.json','w'),indent=1)
print(json.dumps(out,indent=1))
