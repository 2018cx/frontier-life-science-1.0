import pandas as pd, numpy as np
from scipy import stats
A=pd.read_csv('/app/analysis/tables/GSE132903_AD_vs_ND_all_probes.csv')
B=pd.read_csv('/app/analysis/tables/GSE106241_braak_all_probes.csv')
A=A.dropna(subset=['symbol']).groupby('symbol').agg(t_AD=('t','median'),p_AD=('p','median'),nprobe=('probe','nunique'))
B=B.dropna(subset=['symbol']).groupby('symbol').agg(t_braak=('t_braak_adj','median'),rho_braak=('spearman_rho_braak','median'),nprobe_b=('probe','nunique'))
M=A.join(B,how='inner')
out=[f'common_symbols {len(M)}',f'pearson_t_AD_t_braak {stats.pearsonr(M.t_AD,M.t_braak)}',f'spearman {stats.spearmanr(M.t_AD,M.t_braak)}']
sel=M.sort_values('t_braak',key=abs,ascending=False).head(100)
out.append(f'top100_median_abs_t_AD_tau {sel.t_AD.abs().median():.6f}')
out.append(f'all_median_abs_t_AD {M.t_AD.abs().median():.6f}')
out.append(f'MannWhitney {stats.mannwhitneyu(sel.t_AD.abs(),M.t_AD.abs())}')
out.append(f'MAPT {M.loc["MAPT"].to_dict()}')
open('/app/analysis/logs/cross_dataset_signature.log','w').write('\n'.join(out)+'\n')
print('\n'.join(out))
