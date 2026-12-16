import pandas as pd,numpy as np,re,json
from scipy.stats import spearmanr
D=pd.read_csv('data/mave_base100.csv')[['hgvs_pro','score','se']].rename(columns={'score':'signal','se':'signal_se'}).merge(pd.read_csv('data/mave_abundance.csv')[['hgvs_pro','score','se']].rename(columns={'score':'abundance','se':'abundance_se'}),on='hgvs_pro')
D=D[D.hgvs_pro.str.match(r'^p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}$') & ~D.hgvs_pro.str.endswith('Ter')]
out={'n':len(D),'spearman_signal_abundance':float(spearmanr(D.signal,D.abundance).statistic)}
# Simple linear residual; reported as an empirical conditional comparison, not causal decomposition.
b=np.polyfit(D.abundance,D.signal,1);pred=b[0]*D.abundance+b[1];res=D.signal-pred
r=D.hgvs_pro=='p.Pro1104Ala';out['p1104a']={'signal':float(D.loc[r,'signal'].iloc[0]),'abundance':float(D.loc[r,'abundance'].iloc[0]),'signal_residual_after_linear_abundance':float(res[r].iloc[0]),'residual_percentile':float((res<=res[r].iloc[0]).mean())}
print(json.dumps(out,indent=2));json.dump(out,open('results/p1104a_conditional.json','w'),indent=2)
