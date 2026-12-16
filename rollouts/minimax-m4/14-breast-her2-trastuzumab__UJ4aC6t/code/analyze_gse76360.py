import pandas as pd,numpy as np,re,gzip
from scipy import stats
from statsmodels.stats.multitest import multipletests
base='/app/analysis'
# matrix
s=gzip.open(base+'/geo/GSE76360_series_matrix.txt.gz','rt',errors='ignore').read()
a=s.find('!series_matrix_table_begin'); b=s.find('!series_matrix_table_end'); table=s[a+len('!series_matrix_table_begin\n'):b].strip(); d=pd.read_csv(pd.io.common.StringIO(table),sep='\t',low_memory=False)
# sample metadata
lines=s.split('\n'); title=[l for l in lines if l.startswith('!Sample_title')][0].split('\t')[1:]; title=[x.strip('"') for x in title]
chars=[l for l in lines if l.startswith('!Sample_characteristics_ch1')]
meta=pd.DataFrame({'gsm':d.columns[1:],'title':title})
for i,l in enumerate(chars):
 vals=[x.strip('"') for x in l.split('\t')[1:]]
 # identify key before colon
 key=vals[0].split(':')[0] if ':' in vals[0] else f'char{i}'
 meta[key]=vals
meta['subject']=meta.title.str.extract(r'^(\d+)_')[0].astype(int); meta['time']=np.where(meta.title.str.endswith('_P'),'Post','Pre')
# platform
ps=open(base+'/GPL6947_platform.txt',errors='ignore').read(); m=re.search(r'!platform_table_begin\n(.*?)!platform_table_end',ps,re.S); p=pd.read_csv(pd.io.common.StringIO(m.group(1)),sep='\t',low_memory=False); p=p[['ID','Symbol','Entrez_Gene_ID']].drop_duplicates('ID')
# long matrix
long=d.melt(id_vars='ID_REF',var_name='gsm',value_name='log2'); long['ID_REF']=long.ID_REF.astype(str); long=long.merge(p,left_on='ID_REF',right_on='ID',how='left').merge(meta,on='gsm',how='left')
g=long.groupby(['subject','time','gsm','Symbol'],as_index=False).log2.mean(); g=g[g.Symbol.notna() & (g.Symbol!='')]
piv=g.pivot_table(index=['subject','Symbol'],columns='time',values='log2').dropna(subset=['Pre','Post']).reset_index(); piv['delta']=piv.Post-piv.Pre
sel=['ERBB2','ERBB3','EGFR','PIK3CA','AKT1','MAPK1','PTEN','MKI67','PCNA','CCNB1','CCNE2','CDKN1A','CDKN1B','MYC','BCL2','BAX','CASP3','FAS','GZMB','SRC','GRB2','SHC1']
rows=[]
for gene in sel:
 x=piv[piv.Symbol==gene]
 if len(x)==0: continue
 rows.append({'gene':gene,'n_pairs':len(x),'pre_mean':x.Pre.mean(),'post_mean':x.Post.mean(),'mean_delta_log2':x.delta.mean(),'median_delta_log2':x.delta.median(),'paired_t_p':stats.ttest_1samp(x.delta,0).pvalue,'wilcoxon_p':stats.wilcoxon(x.delta).pvalue,'fraction_down':(x.delta<0).mean(),'fraction_up':(x.delta>0).mean()})
o=pd.DataFrame(rows).sort_values('paired_t_p'); print('subjects',piv.subject.nunique(),'genes',piv.Symbol.nunique()); print(o.to_string(index=False)); o.to_csv(base+'/gse76360_selected_gene_effects.tsv',sep='\t',index=False)
# probe-level paired tests (vectorized)
wide=d.set_index('ID_REF'); subs=sorted(meta.subject.unique())
bcols=[]; pcols=[]
for sub in subs:
 bcols.append(meta[(meta.subject==sub)&(meta.time=='Pre')].gsm.iloc[0]); pcols.append(meta[(meta.subject==sub)&(meta.time=='Post')].gsm.iloc[0])
B=wide[bcols].to_numpy(dtype=float); P=wide[pcols].to_numpy(dtype=float); D=P-B
valid=(~np.isnan(D)).sum(axis=1)>=30
tt=stats.ttest_1samp(D[valid],0,axis=1,nan_policy='omit')
pr=pd.DataFrame({'ID_REF':wide.index[valid],'n':(~np.isnan(D[valid])).sum(axis=1),'mean_delta':np.nanmean(D[valid],axis=1),'t':tt.statistic,'p':tt.pvalue})
pr['fdr']=multipletests(pr.p,method='fdr_bh')[1]
print('\nprobe tests',len(pr),'FDR<0.05',int((pr.fdr<.05).sum()),'FDR<0.1',int((pr.fdr<.1).sum())); print(pr.sort_values('p').head(15).to_string(index=False)); pr.to_csv(base+'/gse76360_probe_paired_tests.tsv',sep='\t',index=False)
# response-stratified deltas for selected genes
resp=meta[['subject','response at surgery']].drop_duplicates('subject'); piv2=piv.merge(resp,on='subject',how='left');
print('\nresponse groups',piv2.groupby('response at surgery').subject.nunique().to_dict())
for gene in ['ERBB2','ERBB3','CCNB1','MKI67','PCNA']:
 x=piv2[piv2.Symbol==gene]
 print(gene,x.groupby('response at surgery').delta.agg(['count','mean','median']).to_string())
