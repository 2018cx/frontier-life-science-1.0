from dependency import *
models=pd.read_table(O/'models.tsv',index_col=0);x=group(models.dropna(subset=['relative','rna']));compare(x,'rna');print(pd.crosstab(x.relative>=2,x.rna>=9))
for name,k in [('raw_model','excess'),('RNAi_panel','ERBB2'),('CRISPR_panel','ERBB2')]:
 v=pd.read_table(O/(name+'.tsv'),index_col=0);d=v.dropna(subset=['relative','rna',k]);g=group(d);g['both']=((g.relative>=2)&(g.rna>=9)).astype(int);g['neither']=((g.relative<2)&(g.rna<9)).astype(int);print(name,g.groupby(['both','neither'])[k].agg(['count','median']));compare(g[g.both+g.neither>0],k,'both',1);print('within amp RNA vs effect',st.spearmanr(g[g.relative>=2].rna,g[g.relative>=2][k]))
 if 'GRB7' in d:
  g=group(v.dropna(subset=['relative','GRB7','STARD3','ERBB2']));g['pairExcess']=g.ERBB2-(g.GRB7+g.STARD3)/2;compare(g,'pairExcess')
