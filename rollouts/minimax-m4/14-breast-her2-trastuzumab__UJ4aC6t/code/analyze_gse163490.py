import pandas as pd,numpy as np,re
from scipy import stats
from statsmodels.stats.multitest import multipletests
base='/app/analysis'; d=pd.read_csv(base+'/geo/GSE163490_tables.tsv',sep='\t',low_memory=False); d['VALUE']=pd.to_numeric(d.VALUE,errors='coerce')
d['cell']=d.title.str.extract(r'^([^_]+)')[0]; d['condition']=d.title.str.extract(r'^[^_]+_(.*)_\d+$')[0]
# normalize condition names
print(d.condition.value_counts())
res=[]
for (cell,cond),x in d.groupby(['cell','condition']):
 if cond=='Control': continue
 c=d[(d.cell==cell)&(d.condition=='Control')]
 for mir,g in x.groupby('ID_REF'):
  y=c[c.ID_REF==mir].VALUE
  if len(y)<3 or len(g)<3: continue
  t=stats.ttest_ind(g.VALUE,y,equal_var=False)
  res.append({'cell':cell,'condition':cond,'miRNA':mir,'delta':g.VALUE.mean()-y.mean(),'p':t.pvalue,'n_treat':len(g),'n_control':len(y)})
r=pd.DataFrame(res); r['fdr']=np.nan
for k,ix in r.groupby(['cell','condition']).groups.items():
 ok=r.loc[ix,'p'].notna(); r.loc[ix[ok],'fdr']=multipletests(r.loc[ix[ok],'p'],method='fdr_bh')[1]
print('\ncounts'); print(r.groupby(['cell','condition']).agg(n=('miRNA','size'),fdr05=('fdr',lambda x:(x<.05).sum()),p01=('p',lambda x:(x<.01).sum())).to_string())
print('\nselected'); print(r[r.miRNA.str.contains('26a|30b',case=False,na=False)].sort_values(['cell','condition','p']).to_string(index=False))
# correlation of Herceptin and lapatinib effects within each cell
for cell in r.cell.unique():
 h=r[(r.cell==cell)&(r.condition=='Herceptin')].set_index('miRNA'); l=r[(r.cell==cell)&(r.condition=='Lapatinib')].set_index('miRNA'); o=h[['delta']].join(l[['delta']],lsuffix='_h',rsuffix='_l').dropna(); print(cell,'Herceptin-Lapatinib effect Pearson',stats.pearsonr(o.delta_h,o.delta_l),'Spearman',stats.spearmanr(o.delta_h,o.delta_l))
r.to_csv(base+'/gse163490_tests.tsv',sep='\t',index=False)
