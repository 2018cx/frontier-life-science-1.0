import numpy as np,pandas as pd,json
rows=[]
x=pd.read_excel('/app/data/geo/GSE147333_DEG.xlsx').rename(columns=lambda s:s.strip())
h=x[x['Name']=='HRH1'].iloc[0]
rows.append(dict(series='GSE147333',labels='ctrl1,ctrl2=shNT; HA1,HA2=shH1R',control_replicates='17.4529182634558,16.2118871812565',perturb_replicates='18.5610073602097,19.3896459783961',perturbed_to_non_target_ratio=h[['HA_1','HA_2']].mean()/h[['ctrl_1','ctrl_2']].mean(),has_untreated_cells=False,validates_knockdown=False))
y=pd.read_csv('/app/data/geo/GSE211726_DEG.txt.gz',sep='\t')
h=y[y.symbol=='HRH1'].iloc[0]
rows.append(dict(series='GSE211726',labels='NT1,NT2,NT3=shNT; KD1,KD2,KD3=shHRH1',control_replicates=','.join(str(h['NT'+str(i)]) for i in range(1,4)),perturb_replicates=','.join(str(h['KD'+str(i)]) for i in range(1,4)),perturbed_to_non_target_ratio=h[['KD1','KD2','KD3']].mean()/h[['NT1','NT2','NT3']].mean(),has_untreated_cells=False,validates_knockdown=False,reported_log2fold=h['log2FC_NT_treat_vs_KD'],reported_padj=h['padj_NT_treat_vs_KD']))
d=pd.DataFrame(rows);d.to_csv('/app/analysis/outputs/endothelial_validation.tsv',sep='\t',index=False);print(d.to_json(orient='records',indent=2))
