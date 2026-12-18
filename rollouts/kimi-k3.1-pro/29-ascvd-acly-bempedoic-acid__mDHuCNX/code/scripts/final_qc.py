from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
root=Path('/app/analysis')
# Unfiltered file row, retained INFO, no false replacement by approximate gene location.
cols=['chromosome','position','ea','oa','beta','se','eaf','p','rsid','info','nl','legacy','n','lift','hm','vid']
x=pd.read_csv(root/'data/ldl_ACLY_2Mb.tsv',sep='\t',names=cols)
assert len(x)==6546 and len(x[x['info']>=.8])==6245
assert len(x[(x['info']>=.8)&x.position.between(41866917,41930542)])==156
assert x.p.min()==2.66962339768435e-05
for gene,n,retained in [('PCSK9',738,713),('LDLR',1320,1274)]:
 d=pd.read_csv(root/f'data/ldl_{gene}_interval.tsv',sep='\t',names=cols)
 assert len(d)==n and (d['info']>=.8).sum()==retained
 print(gene,'retained',retained,d.loc[d.p.idxmin(),['rsid','p','beta','se']].to_dict())
print('LDL INFO',x['info'].describe().to_dict())
b=pd.read_csv(root/'tables/ACLY_PheWAS_lipid_ASCVD.csv')
assert len(b)==121
print('rare rows',len(b),'min p',b.p.min(),'bonferroni',b.bonferroni.min())
print('largest European flexible-damaging MI rows', b[(b.type=='binary')&(b['mask']=='flexdmg')&(b.ancestry=='European')][['trait','p','effect','carriers_cases','carriers_controls']].to_dict('records'))
full=json.load(open(root/'data/azphewas_binary.json'))
for row in full['data']['associations']['84cc217e-4775-4b7d-941c-e226a7641ee5']:
 if 'Union#I212' in row['phenotype_name'] and row['ancestry']=='European': print('exact MI record',row)
for label in ['parent','coa']:
 m=Chem.MolFromMolBlock(open(root/f'data/pubchem/{label}_2d.sdf').read(),removeHs=False)
 print(label,rdMolDescriptors.CalcMolFormula(m),'heavy',m.GetNumHeavyAtoms(),'total',m.GetNumAtoms(onlyExplicit=False),m.GetConformer().Is3D())
print('cofactor ligand distances\n',pd.read_csv(root/'tables/6HXM_CoA_S_neighborhood.tsv',sep='\t').head(12).to_string(index=False))
for path in ['paired_plaque_analysis','cad_grch37','provenance_audit']:
 print((root/f'logs/{path}.log').read_text()[-1900:])
