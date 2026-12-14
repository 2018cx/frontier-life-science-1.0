import pandas as pd
from analysis.analyze_expression import load_dataset, compare_groups, expression_matched_null
logcpm, counts, genes, meta = load_dataset('lethal_lung')
idx={g:i for i,g in enumerate(genes)}
members=['AIFM1','MIF','FEN1','APEX1']
cols=[idx[g] for g in members if g in idx]
frame=pd.DataFrame({'parthanatos_nonparp1':logcpm[:,cols].mean(axis=1)})
result=compare_groups(frame,meta,'disease','COVID-19','normal','cell_type_intermediate')
result.to_csv('analysis/results/lethal_parthanatos_nonparp1.csv',index=False)
null=expression_matched_null(logcpm,genes,meta,'disease','COVID-19','normal','cell_type_intermediate',{'parthanatos_nonparp1':members})
null.to_csv('analysis/results/lethal_parthanatos_nonparp1_null.csv',index=False)
print(result.sort_values('q_permutation').head(20).to_string(index=False))
print(null.sort_values('q_expression_matched_null').head(20).to_string(index=False))
