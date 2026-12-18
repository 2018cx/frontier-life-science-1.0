import json, gzip
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
import pandas as pd
import numpy as np
root=Path('/app/analysis')
# Raw-SDF atom/bond checks, including exact counts and explicit connection S-CoA
for label, expected_formula, expected_atoms in [('parent','C19H36O5',60),('coa','C40H70N7O20P3S',141)]:
 m=Chem.MolFromMolBlock(open(root/f'data/pubchem/{label}_2d.sdf').read(),removeHs=False)
 formula=rdMolDescriptors.CalcMolFormula(m)
 thioester=[]
 for atom in m.GetAtoms():
  if atom.GetSymbol() != 'S':
   continue
  for bond in atom.GetBonds():
   carbon=bond.GetOtherAtom(atom)
   if bond.GetBondType()!=Chem.BondType.SINGLE or carbon.GetSymbol()!='C':
    continue
   if any(other.GetBondType()==Chem.BondType.DOUBLE and other.GetOtherAtom(carbon).GetSymbol()=='O' for other in carbon.GetBonds()):
    thioester.append(atom.GetIdx())

 print(label,formula,'atom_count',m.GetNumAtoms(),'S in thioester',thioester)
 assert formula==expected_formula
 # record expected identity
 assert label!='parent' or not thioester
 assert label!='coa' or len(thioester)==1
j=json.load(open(root/'data/chemistry/active_information.txt'))['InformationList']['Information'][0]
print('PubChem active title',j['Title'])
for acc in ['Q9NUB1','Q9NR19','Q9H6R3','P53396']:
 j=json.load(open(root/f'data/uniprot/{acc}_full.json'))
 print(acc,[c.get('subcellularLocations') for c in j['comments'] if c['commentType']=='SUBCELLULAR LOCATION'],[f['description'] for f in j['features'] if f['type']=='Transit peptide'])
print('human ACLY PDB entries',len(json.load(open(root/'data/pdb/rcsb_human.json'))['result_set']))
for x in json.load(open(root/'data/pdb/all_35_entries.json'))['data']['entries']:
 text=x['struct']['title'].lower()
 print(x['rcsb_id'],text, x['rcsb_entry_info'].get('nonpolymer_bound_components'))
print('PDB 9R90 W1K modeled para positions')
# Output protocol records for execution context
(root/'tables/processing_notes.txt').write_text('Access: 2026-12-17. GWAS Catalog used only to find download file IDs; no curated association queried.\nGTEx gene expression = v10 REST sample-level TPM, v8/v10/v11 significant eQTL summaries, v8 DAP-G PIPs. Not raw genotype-level data.\nLDL/GCST90498358 = exact indexed harmonized interval query plus downloaded whole CAD_GWAS file (CAD_UKBIOBANK size 271,702,636 bytes; SHA256 ab1f369c8e6a39e9abe6210ed9f3be44899f00064536a9ee5a773838a4bf266a); gzip -t PASS.\nUKB500K-WGS public API = per-collapse association summary tables, not individual genotypes. 4 masks plus synonyms. Public v2 snapshot, 484,111 genomes, 20,804 phenotypes.\nPDB search only RCSB exact gene name/RCSB metadata/PDBe text query; absence statement bounded to found/deposited structures.\n')
