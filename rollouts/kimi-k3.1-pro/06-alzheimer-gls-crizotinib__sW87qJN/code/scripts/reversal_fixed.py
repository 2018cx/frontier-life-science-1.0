import sys,gzip,pandas as pd,numpy as np
from scipy import stats
x=pd.read_csv('/app/analysis/outputs/GSE106241_braak_alldiff.csv.gz',index_col=0);x['gene']=x.gene.astype(str).str.strip();x=x[x.gene.ne('')&x.gene.ne('nan')&x.gene.ne('<NA>')];g=x.groupby('gene').effect.median()
with gzip.open('/app/data/GPL10558.annot.gz','rt') as f:
 for l in f:
  if l.startswith('ID\t'):a=pd.read_csv(f,sep='\t',names=l.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
# Parse exact token, drop all unannotated probes before score.
mapd=a.set_index('ID').GeneSymbol;print('Drug raw symbol counts',len(mapd),mapd.dropna().value_counts().head(),flush=True)
rng=np.random.default_rng(328)
def enrichment(sig,topn=100):
 sig=sig.copy();sig.index=sig.index.astype(str).str.strip();sig=sig[sig.index.ne('')&sig.index.ne('nan')&sig.index.ne('<NA>')&~sig.index.str.startswith('ILMN_')];sig=sig.groupby(sig.index).mean().dropna();sig=sig.reindex(g.index.intersection(sig.index)).dropna();dis=g.reindex(sig.index)
 print('joined genes',len(sig),flush=True)
 if len(sig)<50:return None
 rho=stats.spearmanr(sig,dis);ranks=sig.rank(ascending=False);ranks_up=sig.rank();upgenes=dis.nlargest(min(topn,len(dis))).index;downgenes=dis.nsmallest(min(topn,len(dis))).index;d=np.mean(ranks.loc[upgenes]);u=np.mean(ranks_up.loc[downgenes]);down=[];up=[]
 for i in range(1000):down.append(ranks.head(min(topn,len(sig))).mean());up.append(ranks_up.head(min(topn,len(sig))).mean())
 return dict(common=len(sig),rho=rho.statistic,rho_p=rho.pvalue,top_up_mean_inverse_rank=d,bottom_down_mean_inverse_rank=u,bottom_up_p=(sum(np.array(down)>=d)+1)/1001,top_down_p=(sum(np.array(up)>=u)+1)/1001)
records=[]
for series in ['GSE59340','GSE59342']:
 d=pd.read_csv('/app/analysis/outputs/'+series+'_crizotinib_times_logFC.csv',index_col=0)
 for time in d:
  sig=d[time].copy();sig.index=pd.Series(sig.index).map(mapd).to_numpy();e=enrichment(sig);print(series,time,e,flush=True);records.append(dict(drug=series+'_'+time,**e))
for plate in ['PF003','FR']:
 d=pd.read_csv('/app/analysis/outputs/'+plate+'_crizotinib_vs_DMSO.tsv',sep='\t');e=enrichment(d.set_index('gene').log2FC.rename_axis(None));print(plate,e,flush=True);records.append(dict(drug=plate+'_crizotinib',**e))
pd.DataFrame(records).to_csv('/app/analysis/outputs/reversal_brain_scores.tsv',sep='\t',index=False)
