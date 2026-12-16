import pandas as pd,numpy as np,re
from scipy import stats
from statsmodels.stats.multitest import multipletests
base='/app/analysis'
d=pd.read_csv(base+'/geo/GSE114082_tables.tsv',sep='\t',low_memory=False)
d['VALUE']=pd.to_numeric(d.VALUE,errors='coerce'); d['ID_REF']=d.ID_REF.astype(str)
# platform mapping
s=open(base+'/GPL14951_platform.txt',errors='ignore').read(); m=re.search(r'!platform_table_begin\n(.*?)!platform_table_end',s,re.S); p=pd.read_csv(pd.io.common.StringIO(m.group(1)),sep='\t',low_memory=False)
p=p[['ID','Symbol','Entrez_Gene_ID']].drop_duplicates('ID'); d=d.merge(p,left_on='ID_REF',right_on='ID',how='left')
d['patient']=d.title.str.extract(r'^(\d+)_')[0].astype(int); d['time']=np.where(d.title.str.endswith('_Post'),'Post','Pre')
d['log2']=np.log2(d.VALUE.clip(lower=1e-9))
# gene-level average per sample
g=d.groupby(['patient','time','gsm','Symbol'],as_index=False).log2.mean()
g=g[g.Symbol.notna() & (g.Symbol!='')]
# paired gene effects
piv=g.pivot_table(index=['patient','Symbol'],columns='time',values='log2').dropna(subset=['Pre','Post']).reset_index(); piv['delta']=piv.Post-piv.Pre
sel=['ERBB2','ERBB3','EGFR','PIK3CA','AKT1','MAPK1','PTEN','MKI67','PCNA','CCNB1','CCNE2','CDKN1A','CDKN1B','MYC','BCL2','BAX','CASP3','FAS','GZMB','SRC','GRB2','SHC1']
rows=[]
for gene in sel:
 x=piv[piv.Symbol==gene]
 if len(x)==0: continue
 try: wp=stats.wilcoxon(x.delta).pvalue
 except Exception: wp=np.nan
 tt=stats.ttest_1samp(x.delta,0)
 rows.append({'gene':gene,'n_pairs':len(x),'pre_mean':x.Pre.mean(),'post_mean':x.Post.mean(),'mean_delta_log2':x.delta.mean(),'median_delta_log2':x.delta.median(),'paired_t_p':tt.pvalue,'wilcoxon_p':wp,'fraction_down':(x.delta<0).mean(),'fraction_up':(x.delta>0).mean()})
o=pd.DataFrame(rows).sort_values('paired_t_p')
print('patients',piv.patient.nunique(),'genes',piv.Symbol.nunique(),'selected rows',len(o))
print(o.to_string(index=False))
o.to_csv(base+'/gse114082_selected_gene_effects.tsv',sep='\t',index=False)
# probe-level global paired tests
pp=d.pivot_table(index=['ID_REF','Symbol'],columns=['patient','time'],values='log2')
# build paired differences per probe
pairs=[]
for idx,row in pp.iterrows():
 vals=[]
 for pat in sorted(d.patient.unique()):
  if (pat,'Pre') in row.index and (pat,'Post') in row.index and pd.notna(row[(pat,'Pre')]) and pd.notna(row[(pat,'Post')]): vals.append(row[(pat,'Post')]-row[(pat,'Pre')])
 if len(vals)>=10:
  vals=np.array(vals); t=stats.ttest_1samp(vals,0); pairs.append({'ID_REF':idx[0],'Symbol':idx[1],'n':len(vals),'mean_delta':vals.mean(),'t':t.statistic,'p':t.pvalue})
pr=pd.DataFrame(pairs); pr['fdr']=multipletests(pr.p,method='fdr_bh')[1]
print('\nprobe tests',len(pr),'FDR<0.05',int((pr.fdr<.05).sum()),'FDR<0.1',int((pr.fdr<.1).sum()))
print(pr.sort_values('p').head(20).to_string(index=False))
pr.to_csv(base+'/gse114082_probe_paired_tests.tsv',sep='\t',index=False)
