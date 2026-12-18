import pandas as pd,numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
f='analysis/data/GSE321679_Normalised_counts_all_samples.xlsx'
for label in ['WT','T315I']:
 sh='K562-WT NT VS T' if label=='WT' else 'K562-T315I NT VS T'
 d=pd.read_excel(f,sheet_name=sh);d.columns=[c.strip() for c in d.columns]
 ctrl=[c for c in d if '-NT-' in c];treat=[c for c in d if re.fullmatch(label+'-T-[123]',c)] if False else [f'{label}-T-{i}' for i in [1,2,3]]
 # columns at 2^value for log-scale, replicate deltas remain log2 difference
 deltas=pd.DataFrame({f'R{i}':np.log2(d[treat[i-1]].clip(lower=.001)/d[ctrl[i-1]].clip(lower=.001)) for i in [1,2,3]})
 print(label,'CONTRASTS',ctrl,treat,'correlations',deltas.corr().to_string(),'TARGETS',deltas.assign(ENSEMBL=d.ENSEMBL,SYMBOL=d.SYMBOL)[d.SYMBOL.isin(['ABL1','BCR','CRKL','STAT5A','STAT5B'])].to_string(index=False))
print('WARNING: 24h transcriptome intervention only; guide abundance may conflict with labeled libraries, no causal reliance')
