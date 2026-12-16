import pandas as pd,numpy as np,re,itertools
from scipy.stats import spearmanr
raw=pd.read_csv('raw216.gz',index_col=0).groupby(level=0).sum();
assert len(raw.columns)==75 and (raw.values>=0).all()
# DESeq-style median-of-ratios scaling, universal nonzero genes only.
x=raw.loc[(raw>0).all(1)]; gm=np.exp(np.log(x).mean(1)); sf=x.div(gm,axis=0).median(0); l=np.log2(raw.div(sf,axis=1)+1)
print('raw matrix shape',raw.shape,'genes for size factors',len(gm),'size factor range',sf.min(),sf.max())
meta={}; id=None
for line in open('GSE216458.geo'):
 if line.startswith('^SAMPLE = '):id=line.strip().split(' = ')[1];meta[id]={}
 if id is None:continue
 if line.startswith('!Sample_title = '):
  t=re.fullmatch(r'(.*) \[(S\d+)\]',line.strip().split(' = ')[1]);meta[id]['title'],meta[id]['sample']=t.groups()
 for field in ('genotype','treatment'):
  if line.startswith(f'!Sample_characteristics_ch1 = {field}: '):meta[id][field]=line.strip().split(': ')[1].rstrip('_')
# Identify donor blocks by matching S suffix across treatments separated by 12, 24, 36, 48.
M=pd.DataFrame(meta).T; columnlookup={i.rsplit('_',1)[1]:i for i in raw}; M['block']=M['sample'].str[1:].astype(int)-M['treatment'].map({'Unstimulated':0,'IL12_50ng_ml':12,'IL23_100ng_ml':24,'IL1b_2_5ng_ml':36,'IL1b_2_5ng_ml_IL23_100ng_ml':48}); M['col']=M['sample'].map(columnlookup)
assert (M.groupby('block').size()==5).all() and (M.groupby('block').genotype.nunique()==1).all() and M['col'].notna().all(); M.to_csv('tables/tcell_samples.tsv',sep='\t')
G=M.groupby('block').genotype.first(); wt=G[G=='WT/WT'].index.tolist(); pv=G[G.str.contains('P1104A')].index.tolist(); print('blocks',G.to_dict());
mapc=M.pivot(index='block',columns='treatment',values='col'); contrasts={'IL12':('IL12_50ng_ml','Unstimulated'),'IL23':('IL23_100ng_ml','Unstimulated'),'IL1b':('IL1b_2_5ng_ml','Unstimulated'),'IL23 over IL1b':('IL1b_2_5ng_ml_IL23_100ng_ml','IL1b_2_5ng_ml')}; markers=['IL17A','IL17F','IL22','IFNG','SOCS3','NFKBIA','CXCL8','IL2'];
Ds={};
for name,(test,control) in contrasts.items():
 d=l[mapc[test]].to_numpy()-l[mapc[control]].to_numpy(); d=pd.DataFrame(d,index=l.index,columns=mapc.index); Ds[name]=d
 print(name,'marker log2FC'); print(d.reindex(markers).assign(WT=d[wt].median(1)).loc[:,['WT']+pv+[65,63]].round(2).to_string());
 # Cross-fit: for every candidate pair, define response genes only in the remaining nine samples, ranking by median induction.
 # This calibrates selection, conditional on exchangeability of the 11 blocks under a null, using each test pair blind.
 def stat(pair,k):
  ref=sorted(set(wt+pv)-set(pair)); refdelta=d[ref].median(1); genes=refdelta[raw.mean(1)>=20].nlargest(k).index
  return d.loc[genes,list(pair)].median(0).mean()-d.loc[genes,ref].median(0).median()
 for k in [25,50,100]:
  pairs=list(itertools.combinations(wt+pv,2)); obs=stat(pv,k); rank=sum(stat(p,k)<=obs+1e-10 for p in pairs);print('cross-fit lower-tail',k,'P1104A mean minus WT median',round(obs,3),'rank',rank,'of',len(pairs))
 for k in [50]:
  tmp=d[wt].median(1); gs=tmp[raw.mean(1)>=20].nlargest(k).index
  print('WT-trained descriptive panel',k,'WT median',round(d.loc[gs,wt].median(0).median(),3),'P1104A',d.loc[gs,pv].median(0).round(3).tolist(),'TYK2 null',round(d.loc[gs,65].median(),3),'IL12RB1 null',round(d.loc[gs,63].median(),3));
  pd.DataFrame(d.loc[gs]).to_csv('tables/tcell_'+name.replace(' ','_')+'.tsv',sep='\t')
