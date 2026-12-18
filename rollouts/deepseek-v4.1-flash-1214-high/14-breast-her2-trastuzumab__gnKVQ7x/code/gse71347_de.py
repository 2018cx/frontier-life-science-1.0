import glob,os,pandas as pd,numpy as np
from parse_cel import parse
from scipy import stats
from statsmodels.stats.multitest import multipletests
import rdata
# map GSM metadata
meta={}
for block in open('/app/data/GSE71347_samples.txt').read().split('^SAMPLE = ')[1:]:
 lines=block.splitlines(); gsm=lines[0]; title=[l.split(' = ',1)[1] for l in lines if l.startswith('!Sample_title = ')][0]
 # parse title Keywords
 meta[gsm]=title
print(meta)
# probe -> coordinates
cdf=rdata.read_rda('/tmp/hgu133plus2cdf/data/hgu133plus2cdf.rda')['hgu133plus2cdf']
arrs={}
for gsm,title in meta.items():
 fs=glob.glob(f'/app/data/geo/71347_cel/{gsm}_*.CEL.gz')
 if not fs: continue
 _,_,cols=parse(fs[0]); a=cols[0].reshape(1164,1164) # row major? either, index values same flattened so probes list indexes
 arrs[gsm]=a
print('arrays',len(arrs))
# get probe intensity from both probes and HER2 signal
for probe in ['210930_s_at','216836_s_at']:
 print('\nPROBE',probe)
 x=cdf[probe].values
 for gsm,a in sorted(arrs.items()):
  # flatten row major; pm col 0
  vals=a.flatten()[x[:,0]]
  print(gsm,meta[gsm][:85],np.log2(vals).mean())
# average both probes log2PM then compare groups among arrays with 24h or 4h. Available groups: control all estrogen/vehicle 24h n6, HER2KD estrogen/vehicle 24h n? 6; 4hr all n6, KD4hr only 2. We'll do main balanced 24h 12 arrays.
def probe_log2(a,probes):
 return np.mean([np.log2(a.flatten()[cdf[p].values[:,0]]) for p in probes],axis=0)
# build matrix probes all; only common ERBB2 probes and compute t on top 1000 variable probe signals to assess global effect
sel=[gsm for gsm in arrs if any(t in meta[gsm] for t in ['24 hrs'])]
print('\n24h samples',len(sel))
groups={g:[gsm for gsm in sel if f'{g} siRNA' in meta[gsm]] for g in ['Control','HER2']}
print({k:len(v) for k,v in groups.items()})
# ERBB2 probe-level
for p in ['210930_s_at','216836_s_at']:
 a=np.log2(np.array([arrs[g].flatten()[cdf[p].values[:,0]].mean() for g in groups['HER2']])); b=np.log2(np.array([arrs[g].flatten()[cdf[p].values[:,0]].mean() for g in groups['Control']]))
 print('ERBB2',p,'ctrl',b,'kd',a,'log2FC',a.mean()-b.mean(),'t',stats.ttest_ind(a,b,equal_var=False))
# all probes in HER2 cells vs control with Welch t, effect size
X=[]; names=[]
for p in cdf.keys():
 try:
  ints=[arrs[g].flatten()[cdf[p].values[:,0]].mean() for g in sel]; X.append(np.log2(np.array(ints)))
 except Exception as e: pass
X=np.array(X).T # samples x probes
print('X',X.shape)
# ensure row order groups
si=[i for i,g in enumerate(sel) if 'HER2 siRNA' in meta[g]]; ci=[i for i,g in enumerate(sel) if 'Control siRNA' in meta[g]]
A=X[si]; B=X[ci]; ma=A.mean(0); mb=B.mean(0); va=A.var(0,ddof=1)/len(si); vb=B.var(0,ddof=1)/len(ci); t=(ma-mb)/np.sqrt(va+vb); p=2*stats.t.sf(np.abs(t),len(si)+len(ci)-2); padj=multipletests(p[np.isfinite(p)],method='fdr_bh')[1]
res=pd.DataFrame({'probe':names,'log2FC':ma-mb,'t':t,'p':p},index=range(len(p)))
# names weren't appended fix
