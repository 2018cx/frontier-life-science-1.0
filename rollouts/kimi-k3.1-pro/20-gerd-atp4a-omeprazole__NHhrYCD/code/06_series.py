from pathlib import Path
import csv
import pandas as pd
import numpy as np
from scipy import stats
root=Path(__file__).resolve().parent.parent
def read(aid):
 rows=list(csv.reader((root/'data/pubchem_assays'/f'{aid}.csv').read_text(encoding='utf-8-sig').splitlines()))
 valid=[r for r in rows[1:] if r and r[0].isdigit() and len(r)==len(rows[0])]
 d=pd.DataFrame(valid,columns=rows[0])
 for item in ['Standard Value','PubChem Standard Value']:
  if item in d:d[item+'_numeric']=pd.to_numeric(d[item],errors='coerce')
 return d
# Same deposited assay group: acidified rabbit gastric-gland HK ATPase vs Na/K ATPase.
a=read(78913).set_index('PUBCHEM_CID')[['PubChem Standard Value_numeric']]
b=read(146855).set_index('PUBCHEM_CID')[['PubChem Standard Value_numeric']]
z=a.join(b,lsuffix='_gland',rsuffix='_NaK',how='inner').dropna()
z=z[(z>0).all(axis=1)]
print('Matched HK/NaK N',len(z),'omeprazole',z.loc['4594'].to_dict())
print('Spearman',stats.spearmanr(z.iloc[:,0],z.iloc[:,1]))
print('log Pearson',stats.pearsonr(np.log(z.iloc[:,0]),np.log(z.iloc[:,1])))
z.to_csv(root/'analysis/tables/matched_78913_146855.csv')
# Same deposited group, gastric vesicle ATPase and in-vivo percentage inhibition.
a=read(78888).drop_duplicates('PUBCHEM_CID').set_index('PUBCHEM_CID')
b=read(183860).drop_duplicates('PUBCHEM_CID').set_index('PUBCHEM_CID')
z=a[['Standard Value_numeric','Standard Units','Standard Relation']].join(b[['Standard Value_numeric','Standard Units','Standard Relation']],lsuffix='_enzyme',rsuffix='_in_vivo',how='inner')
z=z[['Standard Value_numeric_enzyme','Standard Units_enzyme','Standard Relation_enzyme','Standard Value_numeric_in_vivo','Standard Units_in_vivo','Standard Relation_in_vivo']]
assert z["Standard Units_enzyme"].eq('nM').all() and z["Standard Units_in_vivo"].eq('%').all()
z=z[z['Standard Value_numeric_enzyme']>0]
print('Matched enzyme/secretion N',len(z),'rho_IC50_percent',stats.spearmanr(z['Standard Value_numeric_enzyme'],z['Standard Value_numeric_in_vivo']))
print('Omeprazole',z.loc['4594'].to_dict())
z.to_csv(root/'analysis/tables/matched_78888_183860.csv')
for label,subset in [('including_low_bounds',z),('exact_IC50',z[z['Standard Relation_enzyme'].eq('=')])]:
 print(label,'N',len(subset),'directional potency',stats.spearmanr(subset['Standard Value_numeric_enzyme'],-subset['Standard Value_numeric_in_vivo']))
# Activation half-life and physiologic acid-gland inhibition: pH-dependent conversion association only.
a=read(78913)[['PUBCHEM_CID','PubChem Standard Value_numeric']].set_index('PUBCHEM_CID')
b=read(25144)[['PUBCHEM_CID','Standard Value_numeric']].set_index('PUBCHEM_CID')
z=a.join(b,how='inner');z=z[(z>0).all(axis=1)]
print('Activation/rabbit gland N',len(z),'omeprazole',z.loc['4594'].to_dict())
print('half-life and gland IC50 unlogged Spearman',stats.spearmanr(z['Standard Value_numeric'],z['PubChem Standard Value_numeric']))
print('half-life and gland IC50 log vs log Spearman',stats.spearmanr(np.log(z['Standard Value_numeric']),np.log(z['PubChem Standard Value_numeric'])))
z.to_csv(root/'analysis/tables/matched_78913_25144.csv')
# Paired chemical half-lives (one row per compound); `>` and `<` qualifiers are not transformed to true values.
ph={aid:read(aid).drop_duplicates('PUBCHEM_CID').set_index('PUBCHEM_CID')['Standard Value_numeric'] for aid in [25144,25146,25148]}
z=pd.concat(ph,axis=1,keys=ph.keys())
print('pH series shape',z.shape,'omeprazole',z.loc['4594'].to_dict())
for aname,bname in [(25144,25148),(25146,25148),(25144,25146)]:
 x=z[[aname,bname]].dropna()
 print('paired half-lives',aname,bname,'n',len(x),'geometric mean ratio',np.exp(np.log(x[aname]/x[bname]).mean()),'wilcoxon',stats.wilcoxon(x[aname],x[bname]))
print(z.describe().to_string())
z.to_csv(root/'analysis/tables/analogue_half_life_pH.csv')
