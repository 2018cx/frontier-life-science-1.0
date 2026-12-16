import pandas as pd,numpy as np,json,re,os,time
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
samples=json.load(open('/app/data/raw/geo/GSE294021_samples.json')); meta=[]
for s in samples:
 title=s['!Sample_title'][0]; desc=s.get('!Sample_description',[]); lib=[d for d in desc if not d.startswith('Library name:')][-1]
 m=re.match(r'(hiPSC-CMs|HUVEC ECs|hiPSC-FBs) day (\d+) incubation (.*?) rep (\d+)',title)
 cell,day,trt,rep=m.groups(); trt=trt.replace(' TTR Fibrils','').replace('TTR Fibrils','').replace(' TTR Fibril','').replace('TTR Fibril','').strip(); pm=re.search(r'_p(\d+)_',lib)
 meta.append({'gsm':s['gsm'],'library':lib,'cell':cell,'treatment':trt,'replicate':int(rep),'passage':'p'+pm.group(1) if pm else 'p?'})
meta=pd.DataFrame(meta).set_index('library'); cnt=pd.read_csv('/app/data/raw/geo/GSE294021_Raw_counts.tsv.gz',sep='\t',index_col=0); meta=meta.loc[[x for x in meta.index if x in cnt.columns]]; counts=cnt[meta.index].T
allres=[]
for cell,md in meta.groupby('cell'):
 md=md.copy(); md['treatment']=pd.Categorical(md['treatment'],categories=['negative control','WT','V122I','V30M']); md['passage']=md.passage.astype(str)
 c=counts.loc[md.index]; c=c.loc[:,c.sum(axis=0)>=10]
 print('FIT',cell,c.shape,flush=True)
 dds=DeseqDataSet(counts=c,metadata=md,design='~ passage + treatment',quiet=True); dds.deseq2()
 for trt,ref in [('WT','negative control'),('V122I','negative control'),('V30M','negative control'),('V122I','WT'),('V30M','WT')]:
  st=DeseqStats(dds,contrast=['treatment',trt,ref],quiet=True); st.summary(); r=st.results_df.copy(); r['cell']=cell; r['contrast']=trt+'_vs_'+ref; r['gene']=r.index; r=r.reset_index(drop=True); allres.append(r)
  print(cell,trt,'vs',ref,'padj<.05',(r.padj<.05).sum(),'absLFC>1&padj<.05',((r.padj<.05)&(r.log2FoldChange.abs()>1)).sum(),flush=True)
res=pd.concat(allres,ignore_index=True); res.to_csv('/app/analysis/tables/GSE294021_deseq_contrasts.tsv',sep='\t',index=False); print('DONE',res.shape)
