from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu,spearmanr
from rdkit import Chem
p=Path('data/raw'); out=Path('analysis/tables');
m=pd.read_csv(out/'cohort_24q4.tsv',sep='\t'); m=m.sort_values('ModelID');
names=['osimertinib','erlotinib','paclitaxel','bortezomib']; t0='secondary-screen-replicate-collapsed-';
t=pd.read_csv(p/(t0+'treatment-info.csv'),usecols=['column_name','name','dose','screen_id','smiles']).query('name in @names'); ref=Chem.MolToInchiKey(Chem.SDMolSupplier(str(p/'osimertinib.sdf'))[0]);
assert {Chem.MolToInchiKey(Chem.MolFromSmiles(z)) for z in t.loc[t.name.eq('osimertinib'),'smiles'].unique()}=={ref}; print('PRISM compound structure matches CID 71496458')
vi=pd.read_csv(p/(t0+'logfold-change.csv'),usecols=lambda x:x=='Unnamed: 0' or x in set(t.column_name)).rename(columns={'Unnamed: 0':'row_name'}); c=pd.read_csv(p/'secondary-screen-cell-line-info.csv',usecols=['row_name','depmap_id','passed_str_profiling']); c=c[c.passed_str_profiling.astype(str).str.lower().eq('true')]; x=vi.merge(c,on='row_name',validate='one_to_one').rename(columns={'depmap_id':'ModelID'}).drop(columns='row_name').merge(m,on='ModelID',validate='one_to_one');
z=x.melt(id_vars=list(m),var_name='column_name',value_name='lfc').merge(t.drop(columns='smiles'),on='column_name',validate='many_to_one').drop(columns='column_name')
z["lfc"]=pd.to_numeric(z.lfc,errors="coerce")
z.to_csv(out/"prism_luad_doses.tsv",sep="\t",index=False)
def logauc(q):
 q=q.sort_values('dose'); ld=np.log10(q.dose.to_numpy()); a=q.lfc.to_numpy();
 return np.trapezoid(a,ld)/(ld[-1]-ld[0]) if len(a)==8 and np.isfinite(a).all() else np.nan
keys=['name','screen_id','ModelID']; a=z.groupby(keys)[['dose','lfc']].apply(logauc).rename('logauc').dropna().reset_index().merge(m,on='ModelID'); a.to_csv(out/'prism_luad_auc.tsv',sep='\t',index=False);
def summary(a):
 w=a.loc[a.group.eq('WT'),'logauc'];
 if len(w)==0:return
 for g in ['ex19del','L858R','both activating groups']:
  q=a.loc[a.group.isin(['L858R','ex19del'] if g.startswith('both') else [g]),'logauc'];
  if q.empty:continue
  v=mannwhitneyu(q,w,alternative='less',method='exact');print(f'{g}: {len(q)} vs {len(w)}, median {q.median():.3f} vs {w.median():.3f}; superiority={1-v.statistic/(len(q)*len(w)):.3f}, one-sided exact p={v.pvalue:.5g}')
for (n,s),q in a.groupby(['name','screen_id']):
 print(n,s);summary(q.sort_values('ModelID').drop_duplicates('PatientID')); print(q.loc[q.group.isin(['L858R','ex19del']),['CellLineName','group','T790M','logauc']].round(3).to_string(index=False))
for n,q in a.groupby('name'):
 u=q.pivot(index='ModelID',columns='screen_id',values='logauc').dropna();print(n,'overlap',len(u),'spearman',spearmanr(u.iloc[:,0],u.iloc[:,1]).statistic if u.shape[1]==2 and len(u)>1 else None)
print('osimertinib median dose profiles')
print(z[z.name.eq('osimertinib')].groupby(['screen_id','dose','group']).lfc.median().unstack().round(3).to_string())
