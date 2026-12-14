import json
from rdkit import Chem
from rdkit.Chem import Descriptors,rdMolDescriptors,DataStructs
from rdkit.Chem import rdFMCS
comp={}
for cid in ['A1BD4','141','URC']:
 j=json.load(open(f'/app/analysis/chemcomp_{cid}.json'))
 smi=j['rcsb_chem_comp_descriptor']['SMILES']
 mol=Chem.MolFromSmiles(smi)
 comp[cid]={'name':j['chem_comp']['name'],'formula':j['chem_comp']['formula'],'smiles':smi,'canonical_smiles':Chem.MolToSmiles(mol),'molecular_weight':Descriptors.MolWt(mol),'heavy_atoms':mol.GetNumHeavyAtoms(),'hydrogen_bond_donors':rdMolDescriptors.CalcNumHBD(mol),'hydrogen_bond_acceptors':rdMolDescriptors.CalcNumHBA(mol)}
mcs=rdFMCS.FindMCS([Chem.MolFromSmiles(comp['A1BD4']['smiles']),Chem.MolFromSmiles(comp['141']['smiles'])],timeout=30,bondCompare=rdFMCS.BondCompare.CompareOrder,ringMatchesRingOnly=True,completeRingsOnly=True)
out={'components':comp,'allopurinol_oxypurinol_MCS':{'num_atoms':mcs.numAtoms,'num_bonds':mcs.numBonds,'smarts':mcs.smartsString},'formula_difference':'Oxypurinol has one additional oxygen and altered bond orders/hydrogen placement relative to allopurinol; this is a chemical oxidation relationship, not by itself proof of enzymatic conversion.'}
json.dump(out,open('/app/analysis/ligand_analysis.json','w'),indent=2)
print(json.dumps(out,indent=2))
