import pandas as pd,numpy as np,json,re,os,sys,time
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
samples=json.load(open('/app/data/raw/geo/GSE294021_samples.json'))
meta=[]
for s in samples:
 title=s['!Sample_title'][0]; desc=s.get('!Sample_description',[]); lib=[d for d in desc if not d.startswith('Library name:')][-1]
 m=re.match(r'(hiPSC-CMs|HUVEC ECs|hiPSC-FBs) day (\d+) incubation (.*?) rep (\d+)',title)
 cell,day,trt,rep=m.groups(); trt=trt.replace(' TTR Fibrils','').replace('TTR Fibrils','').replace(' TTR Fibril','').replace('TTR Fibril','').strip()
 # passage from library
 pm=re.search(r'_p(\d+)_',lib); passage='p'+pm.group(1) if pm else 'p?'
 meta.append({'gsm':s['gsm'],'library':lib,'cell':cell,'day':int(day),'treatment':trt,'replicate':int(rep),'passage':passage})
meta=pd.DataFrame(meta).set_index('library')
cnt=pd.read_csv('/app/data/raw/geo/GSE294021_Raw_counts.tsv.gz',sep='\t',index_col=0)
# select exact libraries
meta=meta.loc[[x for x in meta.index if x in cnt.columns]]
counts=cnt[meta.index].T
# remove all-zero genes
counts=counts.loc[:,counts.sum(axis=0)>0]
print('counts',counts.shape,'meta',meta.shape,flush=True)
allres=[]
for cell,md in meta.groupby('cell'):
 md=md.copy(); md['treatment']=pd.Categorical(md['treatment'],categories=['negative control','WT','V122I','V30M'])
 md['passage']=md['passage'].astype(str)
 c=counts.loc[md.index]
 # filter low genes to make fit tractable
 c=c.loc[:,c.sum(axis=0)>=10]
 print('\nFIT',cell,c.shape,flush=True)
 dds=DeseqDataSet(counts=c,metadata=md,design='~ passage + treatment',ref_level=['treatment','negative control'],quiet=True)
 dds.deseq2()
 for trt in ['WT','V122I','V30M']:
  st=DeseqStats(dds,contrast=['treatment',trt,'negative control'],quiet=True)
  st.summary()
  r=st.results_df.copy(); r['cell']=cell; r['treatment']=trt; r['gene']=r.index; r=r.reset_index(drop=True)
  allres.append(r)
  print(cell,trt,'padj<.05',(r.padj<.05).sum(),'padj<.01',(r.padj<.01).sum(),'absLFC>1&padj<.05',((r.padj<.05)&(r.log2FoldChange.abs()>1)).sum(),flush=True)
  print(r.sort_values('pvalue').head(8)[['gene','baseMean','log2FoldChange','pvalue','padj']].to_string(index=False),flush=True)
  r.to_csv(f'/app/analysis/tables/GSE294021_deseq_{cell.replace(" ","_")}_{trt}.tsv',sep='\t',index=False)
res=pd.concat(allres,ignore_index=True); res.to_csv('/app/analysis/tables/GSE294021_deseq_all.tsv',sep='\t',index=False)
print('\nDONE',res.shape)
