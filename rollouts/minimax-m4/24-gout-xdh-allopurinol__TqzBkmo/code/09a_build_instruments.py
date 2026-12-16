import numpy as np, pandas as pd
T='/app/analysis/tables'
ur=pd.read_csv(f'{T}/tin2019_urate_gwsig_p5e-8.tsv', sep=r'\s+')
for c in ['Freq1','Effect','StdErr','P-value','n_total_sum']: ur[c]=pd.to_numeric(ur[c],errors='coerce')
ur['pos']=ur['Pos_b37'].astype(int)
ur['maf']=np.minimum(ur.Freq1,1-ur.Freq1)
cand=ur[(ur.maf>=0.01)&(ur.n_total_sum>=300000)].sort_values('P-value')
import bisect
kept=[]; pos_by_chr={}
for _,r in cand.iterrows():
    ch=str(r['Chr']).replace('chr','')
    lst=pos_by_chr.setdefault(ch, [])
    i=bisect.bisect_left(lst, r['pos'])
    near=[]
    if i < len(lst): near.append(lst[i])
    if i > 0: near.append(lst[i-1])
    if any(abs(r['pos']-q) < 1_000_000 for q in near): continue
    kept.append(r); bisect.insort(lst, r['pos'])
inst=pd.DataFrame(kept).reset_index(drop=True)
inst['F']=(inst.Effect/inst.StdErr)**2
inst.to_csv(f'{T}/mr_instruments_urate.tsv', sep='\t', index=False)
print('instruments:', len(inst), 'median F =', round(float(inst.F.median()),1), 'min F =', round(float(inst.F.min()),1), flush=True)
print('median |beta| (mg/dL) =', round(float(inst.Effect.abs().median()),4), flush=True)
open(f'{T}/mr_instrument_rsids.txt','w').write('\n'.join(inst.RSID.astype(str))+'\n')
print(inst.head(8)[['Chr','pos','RSID','Allele1','Allele2','Freq1','Effect','StdErr','P-value','n_total_sum']].to_string(index=False), flush=True)
