"""Compare PubChem mavacamten with the RCSB XB2 chemical component."""
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
import json, pandas as pd

pub=Chem.MolFromMolFile('/app/data/pubchem_mavacamten.sdf',removeHs=False)
pdb=Chem.MolFromMolFile('/app/data/pdb/XB2_ideal.sdf',removeHs=False)
rows=[]
for name,m in [('PubChem CID 117761397',pub),('RCSB XB2 ideal',pdb)]:
    mh=Chem.AddHs(m)
    rows.append({'source':name,'canonical_smiles':Chem.MolToSmiles(m,canonical=True),
                 'isomeric_smiles':Chem.MolToSmiles(m,isomericSmiles=True),
                 'formula':rdMolDescriptors.CalcMolFormula(mh),
                 'exact_mass':Descriptors.ExactMolWt(mh),
                 'heavy_atoms':m.GetNumHeavyAtoms(),'atoms_in_file':m.GetNumAtoms(),
                 'bonds':m.GetNumBonds(),'formal_charge':Chem.GetFormalCharge(m),
                 'inchi':Chem.MolToInchi(m),'inchikey':Chem.InchiToInchiKey(Chem.MolToInchi(m))})
print(pd.DataFrame(rows).to_string(index=False))
# graph match, ignoring stereochemistry and hydrogens
p=Chem.RemoveHs(pub); q=Chem.RemoveHs(pdb)
print('same_formula',rdMolDescriptors.CalcMolFormula(Chem.AddHs(p))==rdMolDescriptors.CalcMolFormula(Chem.AddHs(q)))
print('substructure_pub_in_pdb',p.HasSubstructMatch(q),'pdb_in_pub',q.HasSubstructMatch(p))
print('graph_isomorphism',p.GetNumAtoms()==q.GetNumAtoms() and p.GetNumBonds()==q.GetNumBonds() and p.HasSubstructMatch(q) and q.HasSubstructMatch(p))
# atom element counts
from collections import Counter
print('pub elements',Counter(a.GetSymbol() for a in p.GetAtoms()))
print('pdb elements',Counter(a.GetSymbol() for a in q.GetAtoms()))
# save
pd.DataFrame(rows).to_csv('/app/data/ligand_identity.tsv',sep='\t',index=False)
with open('/app/data/ligand_identity.json','w') as f: json.dump(rows,f,indent=2)
