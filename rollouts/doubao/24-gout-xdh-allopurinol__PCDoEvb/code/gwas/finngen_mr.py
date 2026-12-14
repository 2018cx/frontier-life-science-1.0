import sys; sys.path.insert(0,'/app/analysis')
import pysam, json, pandas as pd, numpy as np, time
from math import erf, sqrt
mapping=json.load(open('/app/analysis/gwas/rsid_hg38_map.json'))
inst=pd.read_csv('/app/analysis/gwas/tin_urate_instruments.tsv',sep=r'\s+')
data="https://finngen-public-data-r12.storage.googleapis.com/summary_stats/release/finngen_R12_GOUT_STRICT.gz"
vf=pysam.TabixFile(data, index="/app/analysis/gwas/finngen_R12_GOUT_STRICT.gz.tbi")
hdr=vf.header[0].lstrip('#').split('\t')
rows=[]
missing=[]
for r in inst.itertuples():
    if r.rsid not in mapping: missing.append(r.rsid); continue
    ch,pos,_=mapping[r.rsid]; pos=int(pos)
    got=None
    for attempt in range(4):
        try:
            for rec in vf.fetch(ch, pos-2000, pos+2000):
                f=dict(zip(hdr,rec.split('\t')))
                if int(f['pos'])==pos:
                    got=f; break
            break
        except Exception as e:
            time.sleep(2*(attempt+1))
    if got is None: missing.append(r.rsid); continue
    rows.append(dict(rsid=r.rsid, bx=r.beta, sx=r.se, a1x=r.a1, a2x=r.a2,
        ref=got['ref'],alt=got['alt'], by=float(got['beta']), sy=float(got['sebeta']),
        p=float(got['pval']), rsids=got['rsids']))
print('matched', len(rows), 'missing', missing)
d=pd.DataFrame(rows)
def align(r):
    x1,x2=r.a1x.lower(),r.a2x.lower()
    if r.alt.lower()==x1 and r.ref.lower()==x2: return 1.0
    if r.alt.lower()==x2 and r.ref.lower()==x1: return -1.0
    return np.nan
d['flip']=d.apply(align,axis=1); d=d.dropna(subset=['flip'])
d['bya']=d.by*d.flip; d['ratio']=d.bya/d.bx
d['se_ratio']=np.sqrt((d.sy/d.bx)**2 + (d.bya*d.sx/d.bx**2)**2)
w=1/d.se_ratio**2
ivw=(w*d.ratio).sum()/w.sum(); se=np.sqrt(1/w.sum()); z=ivw/se
p2=lambda z: 2*(1-0.5*(1+erf(abs(z)/sqrt(2))))
print(f'FinnGen GOUT_STRICT replication: n={len(d)} IVW theta={ivw:.4f} SE={se:.4f} z={z:.2f} p={p2(z):.2e}')
# Egger
X=np.column_stack([np.ones(len(d)),d.bx.values]); W=np.diag((1/d.sy**2).values)
B=np.linalg.solve(X.T@W@X,X.T@W@(d.bya.values))
print('Egger slope=%.4f intercept=%.5f'%(B[1],B[0]))
d.to_csv('/app/analysis/gwas/finngen_mr_harmonized.tsv',sep='\t',index=False)
json.dump(dict(n=len(d),ivw=ivw,se=se,z=z,p=p2(z),egger_intercept=B[0],egger_slope=B[1]),
          open('/app/analysis/gwas/finngen_mr_results.json','w'),indent=1)
