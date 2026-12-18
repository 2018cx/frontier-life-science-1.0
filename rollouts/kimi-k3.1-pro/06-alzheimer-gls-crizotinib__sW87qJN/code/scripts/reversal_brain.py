import sys,gzip
sys.path.insert(0,'/app/analysis/scripts');from load_microarrays import read_matrix
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
x,m=read_matrix('/app/data/GSE106241/GSE106241_series_matrix.txt.gz');x=np.log2(x.clip(.1));m['Braak']=m['braak stage'].astype(int);m['age_num']=m.age.astype(float);m['female']=m['sex (1= female, 2= male)'].eq('1').astype(int);m['apoe']=m['apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)'].astype(float);m['rq']=m['rna quality'].astype(int)
with open('/app/data/GPL24170_full.soft') as f:
 for l in f:
  if l.startswith('ID\t'):a=pd.read_csv(f,sep='\t',names=l.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
D=sm.add_constant(m[['Braak','age_num','female','apoe','rq']]);inv=np.linalg.pinv(D.values);E=x.to_numpy()@inv[1,:];out=pd.DataFrame({'effect':E},index=x.index);out['gene']=a.set_index('ID').reindex(out.index).GeneSymbol;out['probe']=out.index;out.to_csv('/app/analysis/outputs/GSE106241_braak_alldiff.csv.gz',compression='gzip');g=out.dropna(subset=['gene']).groupby('gene').effect.median();print('shared gene universe',g.shape,'GLS',g.get('GLS'),flush=True)
rng=np.random.default_rng(328)
def enrichment(signature,topn=100):
 sig=signature.copy();sig.index=sig.index.astype(str);sig=sig[~sig.index.str.startswith('ILMN_')];sig=sig.groupby(sig.index).mean().dropna();sig=sig.reindex(g.index.intersection(sig.index)).dropna();dis=g.reindex(sig.index)
 if len(sig)<50:return None
 correlation=stats.spearmanr(sig,dis);top_dis=set(dis.nlargest(min(topn,len(dis))).index);bot_dis=set(dis.nsmallest(min(topn,len(dis))).index)
 ranks=sig.rank(ascending=False);up_ranks=sig.rank(ascending=True);down_enrich=np.mean(ranks.loc[list(top_dis)]);up_enrich=np.mean(up_ranks.loc[list(bot_dis)])
 down=[];up=[]
 for i in range(1000):
  down.append(np.mean(ranks.loc[rng.permutation(sig.index)[:len(top_dis)]]));up.append(np.mean(up_ranks.loc[rng.permutation(sig.index)[:len(bot_dis)]]))
 p_down=(sum(np.array(down)<=down_enrich)+1)/1001;p_up=(sum(np.array(up)<=up_enrich)+1)/1001
 return {'n_genes':len(sig),'spearman':correlation.statistic,'spearman_p':correlation.pvalue,'disease_up_inversed_rank':down_enrich,'down_random_p':p_down,'disease_down_inversed_rank':up_enrich,'up_random_p':p_up,'expected_random_rank':len(sig)/2}
records=[]
for series in ['GSE59340','GSE59342']:
 d=pd.read_csv('/app/analysis/outputs/'+series+'_crizotinib_times_logFC.csv',index_col=0);d.index=pd.Series(d.index).map(a.set_index('ID')['GeneSymbol']).fillna(pd.Series(d.index,index=d.index)).to_numpy()
 for c in d:
  sig=d[c].groupby(d.index).mean();print('reversal',series,c,enrichment(sig),flush=True);records.append({'drug':series+'_'+c,**enrichment(sig)})
for plate in ['PF003','FR']:
 d=pd.read_csv(f'/app/analysis/outputs/{plate}_crizotinib_vs_DMSO.tsv',sep='\t');print('reversal PLATE',plate,enrichment(d.set_index('gene').log2FC),flush=True);records.append({'drug':plate,**enrichment(d.set_index('gene').log2FC)})
pd.DataFrame(records).to_csv('/app/analysis/outputs/reversal_brain_scores.tsv',sep='\t',index=False)
