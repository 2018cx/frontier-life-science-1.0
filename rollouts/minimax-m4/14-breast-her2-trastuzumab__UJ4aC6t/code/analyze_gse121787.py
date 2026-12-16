import pandas as pd,numpy as np,re,gzip
from scipy import stats
import statsmodels.formula.api as smf
base='/app/analysis'
s=gzip.open(base+'/geo/GSE121787_series_matrix.txt.gz','rt',errors='ignore').read(); a=s.find('!series_matrix_table_begin'); b=s.find('!series_matrix_table_end'); table=s[a+len('!series_matrix_table_begin\n'):b].strip(); d=pd.read_csv(pd.io.common.StringIO(table),sep='\t',low_memory=False)
lines=s.split('\n'); title=[l for l in lines if l.startswith('!Sample_title')][0].split('\t')[1:]; title=[x.strip('"') for x in title]; chars=[l for l in lines if l.startswith('!Sample_characteristics_ch1')]
meta=pd.DataFrame({'gsm':d.columns[1:],'title':title})
for i,l in enumerate(chars):
 vals=[x.strip('"') for x in l.split('\t')[1:]]; key=vals[0].split(':')[0] if ':' in vals[0] else f'char{i}'; meta[key]=vals
meta['treatment']=np.where(meta.treatment.str.contains('trastuzumab',case=False),'trastuzumab','control'); meta['region']=np.where(meta['tumor region'].str.contains('poor'),'stroma_poor','stroma_rich')
ps=open(base+'/GPL21185_platform.txt',errors='ignore').read(); m=re.search(r'!platform_table_begin\n(.*?)!platform_table_end',ps,re.S); p=pd.read_csv(pd.io.common.StringIO(m.group(1)),sep='\t',low_memory=False); p=p[['ID','GENE_SYMBOL']].drop_duplicates('ID')
long=d.melt(id_vars='ID_REF',var_name='gsm',value_name='signal'); long['ID_REF']=long.ID_REF.astype(str); long=long.merge(p,left_on='ID_REF',right_on='ID',how='left').merge(meta,on='gsm',how='left'); long['log2']=np.log2(pd.to_numeric(long.signal,errors='coerce').clip(lower=1e-9))
g=long.groupby(['gsm','treatment','region','GENE_SYMBOL'],as_index=False).log2.mean(); g=g[g.GENE_SYMBOL.notna() & (g.GENE_SYMBOL!='')]
sel=['ERBB2','ERBB3','EGFR','PIK3CA','AKT1','MAPK1','PTEN','MKI67','PCNA','CCNB1','CCNE2','CDKN1A','CDKN1B','MYC','BCL2','BAX','CASP3','FAS','GZMB','SRC','GRB2','SHC1']
rows=[]
for gene in sel:
 x=g[g.GENE_SYMBOL==gene]
 if len(x)==0: continue
 for region in ['stroma_poor','stroma_rich']:
  z=x[x.region==region]; c=z[z.treatment=='control'].log2; t=z[z.treatment=='trastuzumab'].log2
  rows.append({'gene':gene,'region':region,'n_control':len(c),'n_trastuzumab':len(t),'control_mean':c.mean(),'trastuzumab_mean':t.mean(),'delta_log2':t.mean()-c.mean(),'welch_p':stats.ttest_ind(t,c,equal_var=False).pvalue})
 # interaction via OLS
 try:
  fit=smf.ols('log2 ~ C(treatment)*C(region)',data=x).fit(); inter=[k for k in fit.params.index if ':' in k][0]; ip=fit.pvalues[inter]; ie=fit.params[inter]
 except Exception: ip=np.nan; ie=np.nan
 for r in rows[-2:]: r['interaction_delta']=ie; r['interaction_p']=ip
o=pd.DataFrame(rows); print('samples',g.gsm.nunique(),'genes',g.GENE_SYMBOL.nunique()); print(o.to_string(index=False)); o.to_csv(base+'/gse121787_selected_gene_effects.tsv',sep='\t',index=False)
# global treatment tests within regions, vectorized gene-level
res=[]
for (gene,region),x in g.groupby(['GENE_SYMBOL','region']):
 c=x[x.treatment=='control'].log2; t=x[x.treatment=='trastuzumab'].log2
 if len(c)>=3 and len(t)>=3: res.append({'gene':gene,'region':region,'delta':t.mean()-c.mean(),'p':stats.ttest_ind(t,c,equal_var=False).pvalue})
r=pd.DataFrame(res); from statsmodels.stats.multitest import multipletests
r['fdr']=multipletests(r.p,method='fdr_bh')[1]; print('\ngene tests',len(r),'FDR<.05',int((r.fdr<.05).sum()),'FDR<.1',int((r.fdr<.1).sum())); print(r.sort_values('p').head(20).to_string(index=False)); r.to_csv(base+'/gse121787_gene_tests.tsv',sep='\t',index=False)
