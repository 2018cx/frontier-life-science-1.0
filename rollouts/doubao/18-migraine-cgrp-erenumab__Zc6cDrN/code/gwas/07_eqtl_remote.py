import sys, time, fsspec, pyarrow.parquet as pq
import pandas as pd, numpy as np
QTD=sys.argv[1]; TISSUE=sys.argv[2]
url=f'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000015/{QTD}/{QTD}.all.parquet'
WINDOWS={'CALCA_CALCB':('11',14654997,15333701),'CALCRL':('2',187091946,187698506),'RAMP1':('2',237608893,238173438)}
pf=pq.ParquetFile(fsspec.open(url).open())
t0=time.time(); keep=[]
for r in range(pf.num_row_groups):
    t=pf.read_row_group(r,columns=['chromosome','position']).to_pandas()
    hit=False
    for c,lo,hi in WINDOWS.values():
        if (t.chromosome.astype(str)==c).any():
            sub=t[(t.chromosome.astype(str)==c)&(t.position>=lo)&(t.position<=hi)]
            if len(sub): hit=True
    if hit: keep.append(r)
print(QTD,TISSUE,'candidate row groups:',keep,'pass1',round(time.time()-t0,1),'s',flush=True)
frames=[]
for r in keep:
    t=pf.read_row_group(r,columns=['chromosome','position','rsid','gene_id','pvalue','beta','ref','alt','variant']).to_pandas()
    for name,(c,lo,hi) in WINDOWS.items():
        m=t[(t.chromosome.astype(str)==c)&(t.position>=lo)&(t.position<=hi)].copy()
        if len(m): m['locus']=name; frames.append(m)
if frames:
    out=pd.concat(frames,ignore_index=True)
    out['tissue']=TISSUE; out['qtd']=QTD
    out.to_csv(f'/app/analysis/gwas/eqtl_{QTD}.tsv',sep='\t',index=False)
    print('rows in windows:',len(out))
    sig=out[out.pvalue<5e-8]
    print('GWS eQTL records:',len(sig))
    if len(sig): print(sig[['locus','rsid','gene_id','pvalue','beta']].head(25).to_string(index=False))
else:
    print('no rows in windows')
