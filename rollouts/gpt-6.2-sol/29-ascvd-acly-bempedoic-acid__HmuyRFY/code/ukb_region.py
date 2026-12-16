from pathlib import Path
import requests,concurrent.futures,pandas as pd, json,gzip, numpy as np
from scipy.special import logsumexp
from pyliftover import LiftOver
T=Path('analysis/tables');R=Path('data/raw');L=LiftOver(gzip.open(R/'chain','rb')); base='https://pheweb.org/UKB-SAIGE/api/region/'; codes=['411.4','411.2','411','411.3'];key=['pos','ref','alt']
def get(c):
 p=R/('SAIGE_'+c)
 if not p.exists():
  q={'filter':"chromosome in  '17' and position ge 39023161 and position le 41086795"}; r=requests.get(base+c+'/lz-results/',params=q,timeout=14);r.raise_for_status();p.write_bytes(r.content)
 j=json.loads(p.read_text());print(c,[(k,type(v).__name__) for k,v in j.items()],flush=True);d=j['data'];print(c, 'fields', sorted(d),flush=True)
 return c,pd.DataFrame(d)
with concurrent.futures.ThreadPoolExecutor(6) as e:D=dict(e.map(get,codes))
for c,d in D.items():
 print(c,d.shape,d.columns.tolist(),flush=True)
 d.to_csv(T/('SAIGE_'+c+'_region.tsv'),sep='\t',index=False)
F=pd.read_csv(T/'FIN_LDL.tsv',sep='\t'); F=F[F.af_alt.between(.01,.99)].rename(columns={'beta':'beta_f','sebeta':'se_f','pval':'p_f'});G=pd.read_csv(T/'GLGC_harmonized.tsv',sep='\t')
def lift(p):
 a=L.convert_coordinate('chr17',int(p)-1);return a[0][1]+1 if a and len(a)==1 and a[0][0]=='chr17' and a[0][2]=='+' else -1
liftcache={p:lift(p) for p in D['411'].position.unique()}
def pp(b,se,c,cs):
 def bf(b,v):return .5*(np.log(v/(v+.04))+b*b/v*(.04/(v+.04)))
 x,y=bf(b,se**2),bf(c,cs**2);sx,sy,sxy=logsumexp(x),logsumexp(y),logsumexp(x+y);ss=sx+sy+np.log1p(-np.exp(sxy-sx-sy)); log=np.array([0,sx+np.log(1e-4),sy+np.log(1e-4),ss+np.log(1e-8),sxy+np.log(1e-5)]);return np.round(np.exp(log-logsumexp(log)),6)
for c,d in D.items():
 d['pos']=d.position.map(liftcache);d=d[d.pos.gt(0)&d.af.between(.01,.99)&d.ref.str.len().eq(1)&d.alt.str.len().eq(1)&d.sebeta.gt(0)&d.pvalue.gt(0)].copy();d=d[~d.duplicated(key,keep=False)]
 for n,h,b,se,p in [('FinnGen',F,'beta_f','se_f','p_f'),('GLGC',G,'beta_G','sebeta_G','pval_G')]:
  a=h[key+[b,se,p]].merge(d,on=key,validate='1:1');
  for w in [100000,500000]:
   z=a[a.pos.between(41866916-w,41930551+w)];print(c,n,w,len(z),'posterior',pp(z[b],z[se],z.beta,z.sebeta),'leads',z.nsmallest(1,p)[['pos','ref','alt',b,p,'beta','pvalue']].values.tolist(), z.nsmallest(1,'pvalue')[['pos','ref','alt',b,p,'beta','pvalue']].values.tolist())
