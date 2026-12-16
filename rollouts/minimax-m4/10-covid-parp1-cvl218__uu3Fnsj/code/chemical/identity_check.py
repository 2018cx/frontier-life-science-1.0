#!/usr/bin/env python3
import json
from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Lipinski, rdMolDescriptors
root=Path('/app/analysis/chemical')
props=json.loads((root/'name_props.json').read_text())['PropertyTable']['Properties']
by_cid={str(p['CID']):p for p in props}
rows=[]
for cid in ['71488522','117734810']:
    mol=Chem.MolFromMolFile(str(root/f'cid{cid}.sdf'),removeHs=True)
    rows.append({
      'cid':cid,'title':by_cid[cid]['Title'],'formula':rdMolDescriptors.CalcMolFormula(mol),
      'exact_mass':rdMolDescriptors.CalcExactMolWt(mol),'inchikey':Chem.MolToInchiKey(mol),
      'canonical_smiles':Chem.MolToSmiles(mol,canonical=True),'hbd':Lipinski.NumHDonors(mol),
      'hba':Lipinski.NumHAcceptors(mol),'tpsa':rdMolDescriptors.CalcTPSA(mol),
      'clogp':Crippen.MolLogP(mol),'rotatable_bonds':Lipinski.NumRotatableBonds(mol),
    })
out=pd.DataFrame(rows);out.to_csv(root/'identity_rdkit.csv',index=False);print(out.to_string(index=False))
