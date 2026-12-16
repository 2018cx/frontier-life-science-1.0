import pandas as pd
from scipy.stats import fisher_exact
x=pd.read_csv('/app/analysis/derived/sanger_binary_erbb2_breast.tsv',sep='\t')
# A model is counted dependent if either available platform gives a selective call.
g=x.groupby(['model_id','name','rna_high']).dep.max().reset_index()
ct=pd.crosstab(g.rna_high,g.dep).reindex(index=[False,True],columns=[0,1],fill_value=0)
a=[[int(ct.loc[True,1]),int(ct.loc[True,0])],[int(ct.loc[False,1]),int(ct.loc[False,0])]]
print('unique models',len(g));print(ct);print('Fisher greater',fisher_exact(a,alternative='greater'))
print('high dependent',list(g[(g.rna_high)&(g.dep==1)].name),'high nondependent',list(g[(g.rna_high)&(g.dep==0)].name))
g.to_csv('/app/analysis/derived/sanger_binary_erbb2_line_level.tsv',sep='\t',index=False)
