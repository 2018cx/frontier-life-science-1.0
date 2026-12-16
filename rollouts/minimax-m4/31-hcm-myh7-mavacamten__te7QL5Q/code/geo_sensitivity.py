"""Sensitivity checks for the MYH7 HCM expression result."""
import pandas as pd,numpy as np,gzip,json
from scipy import stats
D='/app/data'
# GSE249925
df=pd.read_csv(D+'/GSE249925_raw_counts.tsv.gz',sep='\t',low_memory=False)
meta=pd.read_csv(D+'/GSE249925_sample_metadata.tsv',sep='\t',dtype=str).set_index('title')
samples=[c for c in df.columns[2:] if c in meta.index]
meta=meta.loc[samples]
counts=df.set_index('Gene_Index')[samples].apply(pd.to_numeric,errors='coerce')
my=counts.loc[counts.index.str.contains('@MYH7@')]
assert len(my)==1
y=my.iloc[0]
g=meta.group.map({'HCM':'HCM','Control':'control'})
# methods
methods={}
# total count CPM
lib=counts.sum(axis=0); cpm=y/lib*1e6
methods['CPM_log2']=np.log2(cpm+1)
# median ratio
pos=(counts>0).all(axis=1); ref=np.exp(np.log(counts.loc[pos]).mean(axis=1)); sf=(counts.loc[pos].div(ref,axis=0)).median(axis=0); sf=sf/np.exp(np.log(sf).mean())
methods['median_ratio_log2']=np.log2(y/sf+1)
# upper quartile
uq=counts.loc[(counts>0).sum(axis=1)>=3].quantile(.75,axis=0); methods['upper_quartile_log2']=np.log2(y/uq*uq.median()+1)
# raw log counts
methods['raw_log2']=np.log2(y+1)
out={}
for name,v in methods.items():
 x=v[g=='HCM']; z=v[g=='control']
 t,p=stats.ttest_ind(x,z,equal_var=False); u,up=stats.mannwhitneyu(x,z)
 out[name]={'log2FC':float(x.mean()-z.mean()),'welch_p':float(p),'mannwhitney_p':float(up),'median_diff':float(x.median()-z.median())}
# leave-one-out median ratio
v=methods['median_ratio_log2']; lo=[]
for s in samples:
 keep=[q for q in samples if q!=s]
 x=v[keep][g.loc[keep]=='HCM']; z=v[keep][g.loc[keep]=='control']
 lo.append(float(x.mean()-z.mean()))
out['median_ratio_leave_one_out_log2FC_min']=min(lo); out['median_ratio_leave_one_out_log2FC_max']=max(lo)
print(json.dumps(out,indent=2)); json.dump(out,open(D+'/GSE249925_MYH7_sensitivity.json','w'),indent=2)
