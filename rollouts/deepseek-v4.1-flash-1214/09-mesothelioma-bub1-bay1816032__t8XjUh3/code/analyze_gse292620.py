import pandas as pd,numpy as np,re,json
from scipy.stats import ttest_1samp,mannwhitneyu
files=['GSE292620_H2052_counts.txt.gz','GSE292620_H2452_counts.txt.gz','GSE292620_H28_counts.txt.gz']
dfs=[]
for f in files:
 p='analysis/data/'+f
 d=pd.read_csv(p,sep='\t',skiprows=1,low_memory=False)
 d['gene']=d.Geneid.str.split('.').str[0]
 sc=[c for c in d.columns if c.endswith('.bam')]
 print(f,d.shape,sc)
 ko=[c for c in sc if re.search(r'_g[0-9]+_[12]\.bam$',c)]
 ctrl=[c for c in sc if '_Ren_' in c]
 if not ko or not ctrl:raise ValueError((f,ko,ctrl))
 for c in sc:d[c]=d[c].astype(float)
 d=d.groupby('gene',as_index=False)[sc].sum()
 # CPM using total protein-coding/gene counts without prefiltering; library sizes below
 libs=d[sc].sum();ko_cpm=d[ko].div(libs[ko],axis=1)*1e6;ctrl_cpm=d[ctrl].div(libs[ctrl],axis=1)*1e6
 cell=f.split('_')[1].replace('counts.txt.gz','')
 x=pd.DataFrame({'gene':d.gene,'ko_cpm':np.log2(ko_cpm.mean(axis=1)+1),'ctrl_cpm':np.log2(ctrl_cpm.mean(axis=1)+1)})
 x['effect']=x.ko_cpm-x.ctrl_cpm;x['cell']=cell
 x['raw_ko_mean']=d[ko].mean(axis=1);x['raw_ctrl_mean']=d[ctrl].mean(axis=1)
 print('  columns KO',ko,'ctrl',ctrl,'library million',libs/1e6)
 dfs.append(x)
allx=pd.concat(dfs)
wide=allx.pivot(index='gene',columns='cell',values='effect');wide['mean']=wide.mean(axis=1);wide['sd']=wide.std(axis=1)
wide['t']=wide['mean']/(wide['sd']/np.sqrt(wide.notna().sum(axis=1))).replace(0,np.nan)
# map symbols
g=pd.read_csv('analysis/data/crispr_ko_supplemental.csv',usecols=['symbol','ensembl_gene_id']).drop_duplicates('ensembl_gene_id').set_index('ensembl_gene_id').symbol
wide['symbol']=g.reindex(wide.index)
sac=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','MAD2L2','TTK','CDC20','FZR1','AURKB','PLK1','NDC80','NUF2','SPC24','SPC25','KNL1','ZW10','ZWILCH','CENPE','KIF2C','TRIP13']
res=wide[wide.symbol.isin(sac)].sort_values('mean')
print('\nSAC results\n',res[['symbol','H2052','H2452','H28','mean','sd']].to_string())
b=wide[wide.symbol=='BUB1'];print('\nBUB1',b[['symbol','H2052','H2452','H28','mean','sd']].to_string())
# BUB1 per line raw/CPM
print('\nBUB1 per-line expressed CPM means');print(allx[allx.gene==b.index[0]][['cell','ko_cpm','ctrl_cpm','raw_ko_mean','raw_ctrl_mean','effect']].to_string(index=False))
# expressed genes filter: control > 2 log2 CPM in at least 2 cell lines
expressed=[]
for cell in ['H2052','H2452','H28']:
 expressed.append(allx[allx.cell==cell].set_index('gene').ctrl_cpm>2)
mask=pd.concat(expressed,axis=1).sum(axis=1)>=2
expr=wide[mask & wide.symbol.notna() & (wide.symbol!='BUB1')]
sac_expr=expr[expr.symbol.isin(sac)]
print('expressed genes',len(expr),'SAC expressed',len(sac_expr));print('SAC expressed genes',sac_expr.symbol.tolist());sac_expr.to_csv('analysis/tables/gse292620_sac_expressed_effects.csv')
u=mannwhitneyu(sac_expr['mean'],expr['mean'],alternative='two-sided')
print('SAC vs expressed MannWhitney U',u,'SAC mean',sac_expr['mean'].mean(),'other mean',expr['mean'].mean())
wide.drop(columns='symbol').assign(symbol=wide.symbol).to_csv('analysis/tables/gse292620_bub1ko_effects.csv')
res.to_csv('analysis/tables/gse292620_sac_effects.csv')
