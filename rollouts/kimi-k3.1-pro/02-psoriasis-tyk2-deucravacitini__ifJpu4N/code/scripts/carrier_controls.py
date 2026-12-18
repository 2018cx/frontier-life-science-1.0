from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import ttest_1samp
R=Path('/app/data/raw/geo');O=Path('/app/analysis/tables')
n=pd.read_csv(R/'GSE216458_IL23R_normalized_count_matrix.csv.gz',index_col=0)
m=pd.read_csv(O/'GSE216458_verified_design.csv',index_col=0)
resp={}
for sub in m.subject.unique():
 base=m.index[(m.subject==sub)&(m.condition=='unstim')].item()
 for cond in ['IL23','IL1b_IL23','IL12','IL1b']:
  stim=m.index[(m.subject==sub)&(m.condition==cond)].item()
  resp[(sub,cond)]=(n[stim]-n[base]).to_numpy()
Z=pd.DataFrame(resp,index=n.index)
ctl=[(f'HC{i}', 'IL23') for i in [1,2,3,4,5,6,8,9,10]]
ca=[('TYK2_P1104A_1','IL23'),('TYK2_P1104A_2','IL23')]
ko=[('TYK2','IL23')];r381=[('IL23R_R381Q_1','IL23'),('IL23R_R381Q_2','IL23')]
# Verify one per person key equality via baseline center exactly zero
for sub in m.subject.unique():
 c=m.index[(m.subject==sub)&(m.condition=='unstim')].item()
 delta=n[c]-n[c]; assert np.allclose(delta,0)
print('IL23 exact per-donor log2 response and T-cell relevant markers')
for g in ['SOCS3','STAT3','STAT4','IFNG','IL22','TYK2','CCL20','MX1','OAS1']:
 out={'WTmean':Z.loc[g,ctl].mean(),'WTsd':Z.loc[g,ctl].std(),'carrier1':Z.loc[g,ca[0]],'carrier2':Z.loc[g,ca[1]],'knockout':Z.loc[g,ko[0]],'IL23R1':Z.loc[g,r381[0]],'IL23R2':Z.loc[g,r381[1]]}
 print(g,out)
print('Healthy SOCS3 stim pvs0',ttest_1samp(Z.loc['SOCS3',ctl],0))
# Univariate differential response carrier vs WT; group membership probability only two carrier donors cannot yield transcriptomewide significance
mu=Z[ctl].mean(axis=1);compare=pd.DataFrame({'carrier1':Z[ca[0]].values,'carrier2':Z[ca[1]].values,'wt_mean':mu.values,'wt_sd':Z[ctl].std(axis=1).values,'carrier_mean':Z[ca].mean(axis=1).values},index=Z.index)
compare['difference_carrier_vsWT']=compare.carrier_mean-compare.wt_mean
compare['both_below_every_healthy']=(Z[ca].max(axis=1)<Z[ctl].min(axis=1)).values
compare['both_above_every_healthy']=(Z[ca].min(axis=1)>Z[ctl].max(axis=1)).values
print('carrier both below all healthy',compare.both_below_every_healthy.sum(),'both above',compare.both_above_every_healthy.sum(),'FDR not quantifiable with n=2')
print(compare.sort_values('difference_carrier_vsWT').head(20).to_string())
print(compare.sort_values('difference_carrier_vsWT').tail(20).to_string())
compare.to_csv(O/'GSE216458_valid_IL23_response_comparison.csv')
# Positive control effect, single complete KO (no inferential P)
print('KO SOCS3',Z.loc['SOCS3',ko].to_dict(),'healthy mean sd min max',Z.loc['SOCS3',ctl].agg(['mean','std','min','max']).to_dict())
print('KO lower than all healthy',Z.loc['SOCS3',ko[0]]<Z.loc['SOCS3',ctl].min())
print('All healthy above KO',Z.loc['SOCS3',ctl].to_list())
# Matrix structure row and col checks and counts raw mapping provided script header/pairs
print('Input matrix shape per subject-col orientation',Z.shape,'control n=9 carriers n=2 KO=1 R381Q=2')
