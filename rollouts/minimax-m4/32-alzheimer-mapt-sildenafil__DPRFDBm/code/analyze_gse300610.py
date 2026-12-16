import os,re
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from geo_meta import sample_table
OUT='/app/analysis/tables'; os.makedirs(OUT,exist_ok=True)
raw=sample_table('/app/data/raw/GSE300610_series_matrix.txt.gz')
meta=pd.DataFrame({'gsm':raw['!Sample_geo_accession'],'title':raw['!Sample_title'],'library':raw['!Sample_description_1'].str.replace('Library name: ','',regex=False),'cell_line':raw['!Sample_characteristics_ch1_2'].str.replace('cell line: ','',regex=False),'genotype':raw['!Sample_characteristics_ch1_4'].str.replace('genotype: ','',regex=False),'treatment':raw['!Sample_characteristics_ch1_5'].str.replace('treatment: ','',regex=False),'replicate':pd.to_numeric(raw['!Sample_characteristics_ch1_6'].str.replace('biological replicate: ','',regex=False))})
meta['time']=meta.treatment.str.extract(r'for (\d+) hours')[0].astype(int)
meta['dose']=meta.treatment.str.extract(r'(\d+) µM')[0].fillna('0').astype(float)
meta['is_sildenafil']=meta.treatment.str.contains('Sildenafil')
meta['is_dmso']=meta.treatment.str.startswith('0.1% DMSO')
meta['is_basal']=meta.treatment.str.contains('no additives')
meta['tpm_col']='TPM_'+meta.library
meta.to_csv(f'{OUT}/GSE300610_metadata.tsv',sep='\t',index=False)
print('samples',meta.shape,'lines',meta.cell_line.nunique(),'conditions',meta.groupby(['dose','time','is_sildenafil','is_dmso']).size().to_string())
G=['MAPT','MAP2','PDE5A','PRKG1','PRKG2','GSK3B','CDK5','AKT1','CREB1','ATF4','BDNF','SYN1','SNAP25','RBFOX3','NEFL','STMN2','GFAP','AIF1','C3','APOE','TREM2','PPP2CA','PPP2R1A','MAPK1','MAPK3','PPP1CA','PPP1CB','PPP1CC','SIRT1','FOXO3']
for fn,label in [('GSE300610_TPM_joined.tab.gz','TPM'),('GSE300610_FPKM_joined.tab.gz','FPKM')]:
 d=pd.read_csv('/app/data/raw/'+fn,sep='\t')
 d=d[d.Gene_Name.isin(G)].copy()
 # collapse duplicate gene names by mean
 prefix='TPM_' if label=='TPM' else 'FPKM_'
 vals=d.set_index('Gene_Name').filter(regex='^'+prefix)
 vals=vals.groupby(level=0).mean()
 vals=vals[prefix+meta.library.values]
 log=np.log2(vals+1)
 log.to_csv(f'{OUT}/GSE300610_{label}_selected_log2.tsv.gz',sep='\t',compression='gzip')
 # paired sildenafil vs DMSO, matched cell line/time/replicate; dose is taken from sildenafil row
 meta['value_col']=prefix+meta.library
 long=log.T.reset_index().rename(columns={'index':'value_col'}).merge(meta[['value_col','tpm_col','library','cell_line','time','dose','replicate','is_sildenafil','is_dmso','is_basal','genotype']],on='value_col',how='left')
 long['key']=long.cell_line+'|'+long.time.astype(str)+'|'+long.replicate.astype(str)
 results=[]; cellres=[]
 for g in [x for x in G if x in log.index]:
  z=long[long[g].notna() & (long.is_sildenafil|long.is_dmso)].copy()
  dz=z[z.is_dmso].set_index('key')[g]
  sz=z[z.is_sildenafil].set_index('key')[[g,'dose','time','cell_line']]
  q=sz.reset_index().merge(dz.rename('dmso'),left_on='key',right_index=True,how='inner')
  if len(q)==0: continue
  q['diff']=q[g]-q['dmso']
  for (time,dose),qq in q.groupby(['time','dose']):
   cell=qq.groupby('cell_line')['diff'].mean()
   if len(cell)<3: continue
   t,pv=stats.ttest_1samp(cell,0)
   results.append({'metric':label,'gene':g,'time':int(time),'dose':float(dose),'n_pairs':len(qq),'n_cell_lines':len(cell),'mean_diff_log2':cell.mean(),'median_diff':cell.median(),'t':t,'p':pv,'mean_sildenafil':qq[g].mean(),'mean_dmso':qq['dmso'].mean()})
   cellres.append({'metric':label,'gene':g,'time':int(time),'dose':float(dose),'cell_line':cell.index,'diff':cell.values})
 r=pd.DataFrame(results)
 if len(r):
  r['q']=np.nan
  for (time,dose),ix in r.groupby(['time','dose']).groups.items():
   ok=r.loc[ix,'p'].notna(); r.loc[ix[ok],'q']=multipletests(r.loc[ix[ok],'p'],method='fdr_bh')[1]
 r.to_csv(f'{OUT}/GSE300610_{label}_paired_tests.tsv',sep='\t',index=False)
 print('\n',label,'tests',len(r)); print(r[r.gene.isin(['MAPT','PDE5A','PRKG1','MAP2','GSK3B','CDK5','CREB1','SNAP25','RBFOX3'])].to_string(index=False))
 # global gene-level paired tests for 10uM 24h, report MAPT rank
 # load full matrix once for global analysis
 full=pd.read_csv('/app/data/raw/'+fn,sep='\t')
 fvals=full.set_index('Gene_Name').filter(regex='^'+('TPM_' if label=='TPM' else 'FPKM_')).groupby(level=0).mean()
 fvals=fvals[('TPM_' if label=='TPM' else 'FPKM_')+meta.library.values]; fl=np.log2(fvals+1)
 for time,dose in [(6,1.0),(6,10.0),(24,1.0),(24,10.0)]:
  sm=meta[(meta.time==time)&(meta.dose==dose)&(meta.is_sildenafil)].copy(); sm['key']=sm.cell_line+'|'+sm.replicate.astype(str)
  dm=meta[(meta.time==time)&(meta.is_dmso)].copy(); dm['key']=dm.cell_line+'|'+dm.replicate.astype(str)
  mm=sm[['key','library','cell_line']].merge(dm[['key','library']],on='key',suffixes=('_s','_d'),how='inner')
  A=fl[prefix+mm.library_s.values].values; B=fl[prefix+mm.library_d.values].values
  diff=pd.DataFrame(A-B,index=fl.index,columns=mm.key.values)
  cellmean=diff.T.groupby(mm.cell_line.values).mean().T
  t,p=stats.ttest_1samp(cellmean.T,0,axis=0)
  out=pd.DataFrame({'gene':fl.index,'mean_diff':cellmean.mean(axis=1).values,'t':t,'p':p}).sort_values('p'); ok=out.p.notna(); out.loc[ok,'q']=multipletests(out.loc[ok,'p'],method='fdr_bh')[1]
  out.to_csv(f'{OUT}/GSE300610_{label}_global_{int(time)}h_{int(dose)}uM.tsv.gz',sep='\t',index=False,compression='gzip')
  m=out[out.gene=='MAPT']
  print('global',label,time,dose,'n genes',len(out),'MAPT',m.to_string(index=False),'rank',out.reset_index(drop=True).index[out.reset_index(drop=True).gene=='MAPT'][0]+1)
