import pandas as pd,numpy as np,json,requests,re,gzip
# Verify chemical identity independent of name and no stereochemistry contradiction.
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors,rdFMCS
ref=Chem.SDMolSupplier('analysis/data/imatinib_cid5291.sdf',removeHs=False)[0]
ref=Chem.RemoveHs(ref);print('IDENTITY_formula',rdMolDescriptors.CalcMolFormula(ref),'SMILES',Chem.MolToSmiles(ref))
for p in ['1IEP','2HYY']:
 molecule=Chem.MolFromPDBBlock(open(f'analysis/data/{p}.pdb').read(),proximityBonding=False,sanitize=False)
 print('PDB注定的化学实体',p,rdMolDescriptors.CalcMolFormula(molecule),'num_components',len(Chem.GetMolFrags(molecule)))
# Affinity exact rows and minimal presentation output
A=pd.read_csv('analysis/data/imatinib_affinity_records.csv')
print('A_PROFILE_WT',A.loc[A.Kinase.isin(['ABL1-nonphosphorylated','ABL1-phosphorylated'])].to_dict('records'))
print('A_NULL_T315I',A.loc[A.Kinase.str.contains('T315I')].to_dict('records'))
# Basic affinity clauses no data are NOT measured wildtype negative.
# case-control FK association in primary status from raw qPCR metadata
lines=[x for x in gzip.open('analysis/data/GSE5550_series_matrix.txt.gz','rt') if x.startswith('!Sample_characteristics_ch1') and 'bcr-abl/G6PDH' in x]
import csv
vals=[v.strip('"') for v in next(csv.reader(lines,delimiter='\t'))[1:]]
pos=[float(v.split('\t')[-1]) for v in vals[8:]];print('CP_FUSION_qPCR_N',len(pos),'values',pos,'normal_metadata',[v.split('\t')[-1] for v in vals[:8]])
print('PRIMARY_INTERVAL_MIN_MAX',min(pos),max(pos),'NORMAL_COUNT',8)
# Densities p
for x in [7,8]:pass
