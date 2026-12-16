import gzip,io,pandas as pd,numpy as np
p='/app/analysis/GSE26476_series_matrix.txt.gz'
raw=[]
with gzip.open(p,'rt') as f:
 for l in f:
  if l.startswith('!series_matrix_table_begin'):
   hdr=next(f).rstrip().split('\t');break
 for l in f:
  if l.startswith('!series_matrix_table_end'):break
  vals=l.rstrip().split('\t');raw.append([vals[0]]+[float(x) for x in vals[1:]])
d=pd.DataFrame(raw,columns=['probe']+[x.strip('"') for x in hdr[1:]]).set_index('probe')
cols=list(d.columns)
# expected: KO+tg reps 1-2, KO 3-4, WT 5-6
print(d.columns.tolist())
ko=d.iloc[:,2:4].mean(axis=1);wt=d.iloc[:,4:6].mean(axis=1);res=d.iloc[:,0:2].mean(axis=1)
out=pd.DataFrame({'KO':ko,'WT':wt,'KO_rescue':res,'KO_minus_WT':ko-wt,'rescue_minus_KO':res-ko,'WT_minus_KO':wt-ko,'rescue_vs_WT':res-wt})
out['reversed_by_rescue']=(np.sign(out['KO_minus_WT'])==np.sign(out['rescue_minus_KO'])) & (out['KO_minus_WT'].abs()>0.5) & (out['rescue_minus_KO'].abs()>0.25)
out.to_csv('/app/analysis/GSE26476_effects.tsv',sep='\t')
print('probes',len(out),'abs WT-KO >0.5',int((out['KO_minus_WT'].abs()>0.5).sum()),'reversed by rescue',int(out.reversed_by_rescue.sum()))
print(out.reindex(out['KO_minus_WT'].abs().sort_values(ascending=False).index).head(25).to_string(float_format=lambda x:f'{x:.3f}'))
print(out[out.reversed_by_rescue].sort_values('KO_minus_WT',ascending=False).head(20).to_string(float_format=lambda x:f'{x:.3f}'))
