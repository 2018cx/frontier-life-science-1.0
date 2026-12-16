import gzip,pandas as pd,numpy as np,re
from scipy.stats import ttest_ind
GENES=['PARP1','PARP2','PARG','AIFM1','IFNB1','ISG15','CXCL10','IL6','TNF','NLRP3','CASP1']
out=[]
def load(f):
 d=pd.read_csv(f,sep='\t',compression='gzip'); g=d['gene_name'] if 'gene_name' in d else d.iloc[:,0].astype(str)
 if 'gene_name' in d: meta=['gene_id','gene_name','length']
 else: meta=[d.columns[0]]
 samples=[x for x in d.columns if x not in meta]
 x=d[samples].apply(pd.to_numeric,errors='coerce').fillna(0)
 lc=np.log2((x.add(.5)).div(x.sum(axis=0)+1)*1e6)
 return dict(zip(g,lc.to_dict('list'))),samples,lc

def report(ds,label,infected,mock):
 # ds gene->all vector wrong construct using table directly below
 pass
# GSE147 parsed with biological series and cell context
f='/app/analysis/gse147.tsv.gz'; d=pd.read_csv(f,sep='\t',compression='gzip'); genes=d.iloc[:,0].astype(str); samples=list(d.columns[1:]); x=d.iloc[:,1:].apply(pd.to_numeric); lc=np.log2((x+.5).div(x.sum(axis=0)+1)*1e6)
for ser,cell in [('Series1','NHBE'),('Series2','A549'),('Series5','A549'),('Series6','A549-ACE2'),('Series7','Calu3'),('Series16','A549-ACE2')]:
 si=[j for j,s in enumerate(samples) if s.startswith(ser+'_') and ('SARS-CoV-2' in s or '_Mock_' in s) and 'Rux' not in s]
 inf=[j for j in si if 'SARS-CoV-2' in samples[j]]; ctl=[j for j in si if '_Mock_' in samples[j]]
 if len(inf)<2 or len(ctl)<2: continue
 for gene in GENES:
  ix=list(genes).index(gene) if gene in set(genes) else None
  if ix is None: continue
  a=lc.iloc[ix,inf].values; b=lc.iloc[ix,ctl].values
  delta=a.mean()-b.mean(); p=ttest_ind(a,b,equal_var=False).pvalue
  out.append([f'{ser} {cell}',gene,len(inf),len(ctl),round(delta,3),round(p,5)])
# GSE148 Calu3 tables: labels include time/strain; controls pooled within matched time. No batch correction.
for f in ['/app/analysis/Calu3_2.tsv.gz','/app/analysis/Calu3_3.tsv.gz']:
 d=pd.read_csv(f,sep='\t',compression='gzip'); g=d.gene_name.astype(str); meta=['gene_id','gene_name','length']; samples=[c for c in d if c not in meta]; x=d[samples].apply(pd.to_numeric,errors='coerce').fillna(0); lc=np.log2((x+.5).div(x.sum(axis=0)+1)*1e6)
 for tm in ['4h','8h','12h','24h']:
  inf=[j for j,s in enumerate(samples) if tm in s and re.search(r'-(S1|S2)-',s)]
  ctl=[j for j,s in enumerate(samples) if tm in s and 'mock' in s.lower()]
  inf=[j for j in inf if 'detached' not in samples[j]]
  if len(inf)<2 or len(ctl)<2: continue
  for gene in GENES:
   ix=list(g).index(gene) if gene in set(g) else None
   if ix is None: continue
   a=lc.iloc[ix,inf].values;b=lc.iloc[ix,ctl].values
   out.append([f'{f.split("/")[-1]} {tm}',gene,len(inf),len(ctl),round(a.mean()-b.mean(),3),round(ttest_ind(a,b,equal_var=False).pvalue,5)])
pd.DataFrame(out,columns=['contrast','gene','n_infected','n_mock','delta_log2CPM','welch_p']).to_csv('/app/analysis/gene_contrasts.csv',index=False)
print(pd.DataFrame(out,columns=['contrast','gene','n_infected','n_mock','delta_log2CPM','welch_p']).to_string(index=False))
