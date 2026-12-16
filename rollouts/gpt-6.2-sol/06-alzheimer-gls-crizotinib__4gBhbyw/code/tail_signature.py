import pandas as pd,numpy as np,pathlib
from scipy.stats import rankdata
from lincs_means import read_head,fname
r=pathlib.Path('data/raw'); t=pathlib.Path('analysis/tables'); m=pd.read_csv(t/'lincs_profile_metadata.tsv',sep='\t').set_index('id'); files=list((r/'profiles').glob('*.tsv')); ids=sorted(p.stem for p in files if m.loc[p.stem,'pert_name']=='crizotinib'); m=m.loc[ids]; x=pd.DataFrame({i:pd.read_csv(r/'profiles'/(i+'.tsv'),sep='\t',index_col=0).iloc[:,0] for i in ids}).T; controls=read_head(fname('cpmeans'),700); y=pd.concat([x,controls]); lm=set(pd.read_csv(r/'lincs2017_genes.gz',sep='\t').query('pr_is_lm == 1').pr_gene_symbol);
for p in [t/'sig1297_CA1.tsv']+sorted(t.glob('seaSig*braak.tsv')):
 sig=pd.read_csv(p,sep='\t',index_col=0).iloc[:,0].dropna().sort_values(); sig=sig[sig.index.isin(lm)&sig.index.isin(y.columns)]; ranks=pd.DataFrame((rankdata(y.loc[:,sig.index].to_numpy(),axis=1)-1)/(len(sig)-1),index=y.index,columns=sig.index)
 for K in (50,100):
  d=ranks.iloc[:,-K:].mean(1)-ranks.iloc[:,:K].mean(1); drug=d.loc[ids]; dd=m.assign(d=drug).groupby(['cell_line','pert_time','pert_dose']).d.median().groupby('cell_line').median(); ct=d.loc[controls.index]; val=ct['crizotinib']; print(p.stem,'K',K,'genes',len(sig),'equal-cell median',round(dd.median(),5),'NEU/NPC',dd.reindex(['NEU','NPC']).round(5).to_dict(),'putative-reversal mean-profile rank',int((ct<=val).sum()),'/',len(ct),'mean-profile value',round(val,5));
