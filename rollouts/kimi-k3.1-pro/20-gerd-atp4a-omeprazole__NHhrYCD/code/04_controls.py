from pathlib import Path
from scipy.io import mmread
from scipy import stats
import pandas as pd
import numpy as np
import gzip
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
root=Path(__file__).resolve().parent.parent
def read_sample(prefix,features_path):
 f=pd.read_csv(features_path,sep='\t',header=None)
 b=pd.read_csv(root/'data/geo/GSE302888'/f'{prefix}_barcodes.tsv.gz',sep='\t',header=None)
 m=mmread(gzip.open(root/'data/geo/GSE302888'/f'{prefix}_matrix.mtx.gz')).tocsr()
 return f,b,m
normal_features=pd.read_csv(root/'data/geo/GSE302888/features.tsv.gz',sep='\t',header=None)
for prefix in ['Normal-SI']:
 f,b,m=read_sample(prefix,root/'data/geo/GSE302888'/f'{prefix}_features.tsv.gz')
 print(prefix,m.shape,len(f),len(b),m.sum())
 mapping={str(row[1]):i for i,row in f.iterrows()}
 q=[g for g in ['ATP4A','ATP4B','ATP12A','HRH2','CCKBR','CHRM3','KCNE2','EPCAM','PTPRC','MUC2','CHGA','CHGB','GAST'] if g in mapping]
 s=pd.DataFrame(m[[mapping[g] for g in q]].T.todense(),columns=q)
 for g in q:print(prefix,g,'positive',int((s[g]>0).sum()),'total counts',int(s[g].sum()),'median+',float(np.median(s.loc[s[g]>0,g]).item()) if (s[g]>0).any() else None)
 print(prefix,'ATP12A strong cells',(s.ATP12A>=5).sum(),'ATP4A+',(s.ATP4A>0).sum())
if len(normal_features):
 # crosscheck multiple feature IDs are not collapsed
 print('duplicate feature symbols',normal_features[1].duplicated().sum())
# Identity / target-match and model link; no docking computed
p=Chem.SDMolSupplier(str(root/'data/pubchem/omeprazole_4594.sdf'))[0]
print('PubChem SDF atoms',p.GetNumAtoms(),'formula',CalcMolFormula(p),'InChIKey',Chem.MolToInchiKey(p))
# reference ions measured in the gastric alpha coordinates
for line in (root/'data/pdb/6JXK.cif').read_text().splitlines():
 if line.startswith('HETATM') and ' K ' in line and ' K   ' in line:
  print('6JXK K coordinate',line)
  break
