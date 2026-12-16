import pandas as pd, numpy as np,pysam
from scipy import stats
from coloc import *
import sys
pnl=pd.read_csv(P/'integrated_call_samples_v3.20130502.ALL.panel',sep='\t');fin=pnl[pnl['pop']=='FIN']['sample'].tolist();eur=pnl[pnl['super_pop']=='EUR']['sample'].tolist();print('LD panels',len(fin),len(eur),flush=True)
key=lambda x:(x.pos,x.ref,x.alt)
rows={}; windows=400000
gs={n:fg(n) for n in ends}; qs={s:qt(s) for s in ['QTD000271','QTD000356','QTD000454','QTD000584']}
getkeys=lambda x:set(x[['pos','ref','alt']].itertuples(index=False,name=None))
keep=set.union(*(getkeys(d[d.af_alt.between(.01,.99)&d.pos.between(lo-windows,hi+windows)]) for d in gs.values()))|set.union(*(getkeys(d[d.maf.ge(.01)&d.pos.between(lo-windows,hi+windows)]) for d in qs.values()))
with pysam.VariantFile(str(P/'ref16.vcf.gz'),ignore_truncation=True) as f:
 samples=[s for s in eur if s in f.header.samples]; nl=[i for i,s in enumerate(samples) if s in fin];f.subset_samples(samples)
 try:
  for r in f:
   if len(r.alleles)!=2:continue
   k=(r.pos,r.ref,r.alts[0]);
   if k in keep:
    a=np.array([tuple(r.samples[s]['GT']) for s in samples],dtype=float)
    if np.isfinite(a).all():rows[k]=a.sum(axis=1)
 except (OSError,ValueError) as e: print('VCF iteration ended with',e,flush=True)
print('available LD data',len(rows),min(x[0] for x in rows),max(x[0] for x in rows),flush=True)
for name,si in [('FIN',nl),('EUR',list(range(len(samples))))]:
 def std(r):
  r=r[si]; v=r.std();return (r-r.mean())/v if v>0 else np.full(len(r),np.nan)
 def best(d):
  d=d.copy().sort_values('pvalue'); d['k']=[key(x) for x in d.itertuples()];return d[d.k.isin(rows.keys())].copy().reset_index(drop=True)
 def condit(d,leads):
  assert all(x in set(d.rsid) for x in leads),(name,leads)
  x=np.stack([std(rows[k]) for k in d.k]); z=d.beta.to_numpy()/d.se.to_numpy(); ix=[list(d.rsid).index(q) for q in leads]; l=x[ix]; ldl=l@l.T/x.shape[1];r=x@l.T/x.shape[1]; m=np.linalg.inv(ldl); v=1-np.sum((r@m)*r,axis=1)
  g=d.copy();g['zcond']=np.divide(z-r@m@z[ix],np.sqrt(np.maximum(v,1e-12)));g['pcond']=2*stats.norm.sf(np.abs(g.zcond));g.loc[v<=.05,['zcond','pcond']]=np.nan;g['r0']=r[:,0];return g
 print(name,'LD check same variants:',flush=True)
 g=gs[ends[0]]; d=best(g[g.af_alt.between(.01,.99)&g.pos.between(lo-windows,hi+windows)]); markers=['rs144651842','rs74630264','rs76715626','rs2283563','rs3024560','rs1805010','rs1801275','rs6498011','rs8060025','rs2239348'];
 mk=d[d.rsid.isin(markers)].set_index('rsid');print(np.round(np.corrcoef(np.stack([rows[k][si] for k in mk.k])),2) if len(mk)>1 else mk);print(list(mk.index))
 for nm,g in gs.items():
  d=best(g[g.af_alt.between(.01,.99)&g.pos.between(lo-windows,hi+windows)]); print(name,nm,'n',len(d),'top raw',d[['rsid','pvalue']].head(3).values.tolist());
  if not all(q in set(d.rsid) for q in ['rs144651842','rs2283563']):continue
  for leads in [['rs144651842'],['rs144651842','rs2283563']]:
   r=condit(d,leads);print(name,nm,leads,'top',r.nsmallest(4,'pcond')[['rsid','pos','r0','zcond','pcond']].to_dict('records'));
   if nm==ends[0]: print(r[r.rsid.isin(markers)][['rsid','pos','r0','zcond','pcond']].to_string(index=False));r.to_csv(T/f'cond_{name}_{len(leads)}.tsv.gz',sep='\t',index=False)
