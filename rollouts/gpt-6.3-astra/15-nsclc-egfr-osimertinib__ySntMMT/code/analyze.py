import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu
base='/app/analysis/'
eff=pd.read_csv(base+'CRISPRGeneEffect.csv',index_col=0)
model=pd.read_csv(base+'Model.csv')
mut=pd.read_csv(base+'OmicsSomaticMutations.csv')
print('shapes',eff.shape,model.shape,mut.shape)
print('mut cols',mut.columns.tolist())
print('egfr col',[x for x in eff.columns if x.startswith('EGFR ')])
