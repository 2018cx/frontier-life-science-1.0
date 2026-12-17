from pathlib import Path
import pandas as pd,numpy as np,scipy.stats as ss, itertools,re
raw=Path('raw'); f=next(raw.glob('GSE191054*.gz'));d=pd.read_table(f);samples=(raw/'GSE191054.txt').read_text().split('^SAMPLE = ')[10:27];print(samples[0].splitlines()[0],samples[-1].splitlines()[0]);print(set([s for t in samples for s in t.splitlines() if 'organism_ch1' in s or 'characteristics_ch1' in s]));print([s[-550:] for s in samples[-1].splitlines() if 'growth_protocol_ch1' in s]);
cols=d.columns[8:];d['symbol']=d['Annotation/Divergence'].str.split('|',regex=False).str[0];t=d.groupby('symbol')[cols].mean();print(d.shape,len(t),t.sum().round(1).values)
# Small panel to characterize response, no pairing assumed. Exact label permutation on log TPM.
idx=np.array(list(itertools.combinations(range(10),5)));result=[]
for gene in ['IL1B','CXCL8','TNF','IL6','NLRP3','CCL2','CXCL2','XDH','RPLP0','TBP']:
 if gene not in t.index:print('absent',gene);continue
 x,y,z=[t.loc[gene,cols[cols.str.startswith(k)]].values for k in ['PBS','MSU','LPS']];a=np.log2(np.r_[x,y]+1);v=a[idx].mean(1)*2-a.mean()*2;p=np.mean(abs(v)>=abs(v[0])-1e-10)
 result.append([gene,sum(d.symbol==gene),*map(np.median,[x,y,z]),-v[0],p,np.mean(y[:,None]>x),np.mean(np.log2(1+z))-np.mean(np.log2(1+x))]);
res=pd.DataFrame(result,columns='symbol rows PBS_med MSU_med LPS_med MSU_diff p MSU_gt_PBS LPS_diff'.split());res['q']=ss.false_discovery_control(res.p);print(res.round(4).to_string(index=False));res.to_csv('tables/cell.tsv',sep='\t',index=False);t.loc[res.symbol].to_csv('tables/TPM.tsv',sep='\t')
print('metadata audit')
for t1 in samples:
 if 'organism_ch1 = Homo sapiens' not in t1:print(t1.splitlines()[:2],[i for i in t1.splitlines() if 'organism_ch1 =' in i])
r=[]
for g in res.symbol:
 x=t.loc[g,cols[cols.str.startswith('PBS')]][1:].values;y=t.loc[g,cols[cols.str.startswith('MSU')]].values;z=np.log2(np.r_[x,y]+1);ix=np.array(list(itertools.combinations(range(9),4)));delta=(z.sum()-z[ix].sum(1))/5-z[ix].mean(1);r.append([g,np.median(x),np.median(y),delta[0],np.mean(abs(delta)>=abs(delta[0])-1e-10),np.mean(y[:,None]>x)])
res2=pd.DataFrame(r,columns='gene PBS4 MSU5 diff p pairwise'.split());res2['q']=ss.false_discovery_control(res2.p);print(res2.round(5).to_string(index=False));res2.to_csv('tables/cell_clean.tsv',sep='\t',index=False)
