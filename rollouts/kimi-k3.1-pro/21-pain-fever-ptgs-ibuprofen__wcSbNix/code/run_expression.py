import gzip,csv,os
import numpy as np,pandas as pd
from scipy import stats
BASE='/app'
os.makedirs(BASE+'/analysis/tables',exist_ok=True)
def save(df,name):df.to_csv(BASE+'/analysis/tables/'+name+'.csv',index=False)
def contrast(control,treatment):
 a=np.asarray(control,float);b=np.asarray(treatment,float)
 diff=b.mean()-a.mean();se=np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))
 p=stats.ttest_ind(b,a,equal_var=False).pvalue if se>0 else np.nan
 return {'control_n':len(a),'test_n':len(b),'control_mean':a.mean(),'test_mean':b.mean(),'log2_effect':diff,'fold_change':2**diff,'welch_p':p}
def reread_geo(gse):
 meta={};rows=[];ids=[];table=False
 with gzip.open(f'{BASE}/data/raw/{gse}_series_matrix.txt.gz','rt') as f:
  for line in f:
   if line.startswith('!series_matrix_table_begin'):table=True;ids=next(csv.reader([next(f)],delimiter='\t'));continue
   if line.startswith('!series_matrix_table_end'):break
   if not table and line.startswith('!Sample_'):
    key=line.split('\t',1)[0];meta[key]=next(csv.reader([line],delimiter='\t'))[1:]
   if table and line.startswith(('10350516\t','10471721\t')):
    parts=next(csv.reader([line],delimiter='\t'));rows.append({ids[0]:parts[0],**dict(zip(ids[1:],map(float,parts[1:])))})
 assert len(meta['!Sample_geo_accession'])==len(ids)-1
 return meta,rows
meta,rows=reread_geo('GSE34673')
samples=pd.DataFrame({'gsm':meta['!Sample_geo_accession'],'title':meta['!Sample_title']})
samples['genotype']=samples.title.str.extract(r'\b(KO|WT)\b')[0]
samples['treatment']=samples.title.str.extract(r'\b(LPS|SALINE)\b')[0]
assert {'WT','KO'}==set(samples.genotype) and {'LPS','SALINE'}==set(samples.treatment)
statsrows=[];merged=[]
for row in rows:
 d=samples.copy();d['log2']=d.gsm.map(row)
 gene='Ptgs2' if row['ID_REF']=='10350516' else 'Ptgs1'
 merged.append(d.assign(gene=gene))
 for geno in ('WT','KO'):
  x=d[d.genotype==geno]
  statsrows.append({'gene':gene,'genotype':geno,'contrast':'LPS - SALINE',**contrast(x.loc[x.treatment=='SALINE','log2'],x.loc[x.treatment=='LPS','log2'])})
 lumber=d[d.genotype=='WT'].groupby('treatment').log2.mean()
 kolumber=d[d.genotype=='KO'].groupby('treatment').log2.mean()
 wt_sal=d[(d.genotype=='WT')&(d.treatment=='SALINE')].log2
 ko_sal=d[(d.genotype=='KO')&(d.treatment=='SALINE')].log2
 interaction=(kolumber['LPS']-kolumber['SALINE'])-(lumber['LPS']-lumber['SALINE'])
 statsrows.append({'gene':gene,'genotype':'KO-WT','contrast':'genotype-by-LPS interaction','log2_effect':interaction,'fold_change':2**interaction,'difference_of_differences':True})
r=pd.DataFrame(statsrows);r['bonferroni_p2']=np.minimum(r.get('welch_p',np.nan)*2,1)
save(r,'GSE34673_contrasts');save(pd.concat(merged),'GSE34673_ptgs_values')
print('GSE34673 group sizes');print(samples.groupby(['genotype','treatment']).size())
print(r.to_string(index=False))
# Downstream PGE2 administration in cultured mouse DRG and PTGS1/2 levels.
x=pd.read_excel(BASE+'/data/raw/GSE268606_Kantarci_RNAseq_FPKM.xlsx',sheet_name='FPKM')
x.columns=['Gene name']+list(x.columns[1:])
sub=x[x['Gene name'].astype(str).str.lower().isin(['ptgs1','ptgs2'])]
cols=[c for c in x if 'Untreated' in c or 'PGE2_Treated' in c]
sub=sub[['Gene name']+cols];save(sub,'GSE268606_ptgs_expression')
print('\nGSE268606 PGE2-treated DRG')
for _,row in sub.iterrows():
 a=row[[c for c in cols if 'Untreated' in c]].astype(float);b=row[[c for c in cols if 'PGE2_Treated' in c]].astype(float)
 print(row['Gene name'],contrast(np.log2(a+0.01),np.log2(b+0.01)))
# iSN inflammatory soup (T9,T35 differentiation batches), raw counts; no renormalization across samples.
x=pd.read_csv(BASE+'/data/raw/GSE268585_genecounts_iSN_IS.csv.gz',index_col=0)
sub=x[x.gene_symbol.isin(['PTGS1','PTGS2'])]
save(sub.reset_index(),'GSE268585_ptgs_counts')
print('\nGSE268585 inflammatory soup')
for batch in ('T9','T35'):
 for index,row in sub.iterrows():
  a=row[[batch+'_N2_1',batch+'_N2_2']].values
  b=row[[batch+'_IS_1',batch+'_IS_2']].values
  print(batch,row.gene_symbol,'control',a,'soup',b,'control_total',a.sum(),'soup_total',b.sum())
# Save per-line raw count matrix and its grand sums to expose pseudoreplicate limits.
tot={a:sub[[c for c in sub.columns if c.startswith(a)]].sum(axis=1).values for a in ('T9','T35')}
save(pd.DataFrame(tot,index=sub.gene_symbol).reset_index(names='gene'),'GSE268585_per_differentiation_counts')
