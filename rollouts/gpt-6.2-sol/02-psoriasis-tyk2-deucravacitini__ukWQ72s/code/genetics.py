import json,gzip,itertools
import numpy as np,pandas as pd
from scipy.stats import norm,chi2
from scipy.special import logsumexp
from scipy.linalg import solve
names=['rs34536443','rs35018800','rs12720356','rs2304256']; pos37=[10463118,10464843,10469975,10475652]; alts=['C','A','C','A']; aaref=['P','A','I','V']; aaalt=['A','V','S','F']; refs=['G','G','A','C'];
var=[]
for n,p,r,a,x,y in zip(names,pos37,refs,alts,aaref,aaalt):
 j=json.load(open(n+'.raw'))[0]; t=[t for t in j['transcript_consequences'] if t['transcript_id']=='ENST00000525621' and t['variant_allele']==a][0]; assert t['amino_acids']==f'{x}/{y}',t
 var.append(((j['start'],r,a),(p,r,a),x+str(t['protein_start'])+y))
fg=pd.read_csv('fg19.tsv',sep='\t').set_index(['pos','ref','alt']); pan=pd.read_csv('pan19.tsv',sep='\t').set_index(['pos','ref','alt']); chip=pd.read_csv('chip.raw',compression='gzip',sep='\t',low_memory=False); chip=chip[chip.rsid.isin(names)].sort_values('p').drop_duplicates('rsid').set_index('rsid');
print('VARIANTS and per alternate allele OR with 95% Wald CI; P from release')
for n,(m,l,aa) in zip(names,var):
 f,p,c=fg.loc[m],pan.loc[l],chip.loc[n]; assert (c.pos,c.other_allele,c.effect_allele)==l; assert p.low_confidence_EUR!=True
 print(n,*m,*l,aa)
 for s,b,se,pv in [('FinnGen',f.beta,f.sebeta,f.pval),('Pan-UKB EUR',p.beta_EUR,p.se_EUR,10**-p.neglog10_pval_EUR),('Immunochip',c.beta,c.se,c.p)]:
  print(f'{s:12} {b:+.5f} {se:.5f} {pv:.4g} '+ ' '.join(f'{i:.3f}' for i in np.exp(b+np.array([0,-1.96,1.96])*se)))
print('FinnGen top variants:');print(fg.nsmallest(12,'pval')[['rsids','nearest_genes','pval','beta','af_alt']].to_string())
panel=pd.read_csv('eurpanel.raw',sep='\t'); pops=panel.set_index('sample')['pop']; vcf=gzip.open('ld19.vcf.tsv.gz','rt'); header=next(vcf).strip().split('\t'); sel={k:np.array([i for i,h in enumerate(header) if h in set(pop.index)]) for k,pop in [('FIN',pops[pops=='FIN']),('other_EUR',pops[pops.isin(['CEU','GBR','IBS','TSI'])]),('EUR',pops[pops.isin(['FIN','CEU','GBR','IBS','TSI'])])]}
keys=[]; X=[]; snpset=set(fg.index)
for ln in vcf:
 cols=ln.rstrip().split('\t'); s=cols[3]; a=cols[4]; pos=int(cols[1]); key=(pos,s,a)
 if key not in snpset or len(s)!=1 or len(a)!=1:continue
 g=[cols[i] for i in sel['EUR']]
 if any(len(k)!=3 or k[1]!='|' or k[0] not in '01' or k[2] not in '01' for k in g):continue
 X.append(np.fromiter((int(k[j]) for k in g for j in (0,2)),dtype=np.float32)); keys.append(key)
X=np.array(X); lookup={k:i for i,k in enumerate(keys)}; colsel={lab:np.isin(sel['EUR'],s).repeat(2) for lab,s in sel.items()}; ti=[lookup[v[0]] for v in var]
for k,c in colsel.items():
 Z=X[:,c].copy(); print(k,'N',Z.shape[1]//2,'alt_count',Z[ti,:].sum(1).astype(int)); Z-=Z.mean(1)[:,None]; norms=np.linalg.norm(Z,axis=1); Z/=np.maximum(norms[:,None],1e-20); R=Z@Z[ti].T
 print('coding signed LD r:\n',pd.DataFrame(R[ti,:],index=names,columns=names).round(4).to_string());
 if k in ('FIN','EUR'):
  for i,key in enumerate(ti):
   order=np.argsort(-R[:,i]**2,kind='stable')[:8]
   print('tags',names[i],[(keys[j],str(fg.loc[keys[j]].rsids),round(float(R[j,i]**2),3),float(fg.loc[keys[j]].pval)) for j in order]);
 if k not in ('FIN','EUR'):continue
 iv=np.array(ti); r=R[iv,:].astype(float); print('joint model using external LD (Wald-based summary approximation)')
 fs=[('FinnGen',fg,'beta','sebeta',0)]+([('Pan-UKB EUR',pan,'beta_EUR','se_EUR',1)] if k=='EUR' else [])
 for st,dat,b,s,build in fs:
  f=dat.loc[[v[build] for v in var]]; z=f[b].to_numpy()/f[s].to_numpy(); joint=solve(r,z,assume_a='pos'); rInv=np.linalg.inv(r); print(st)
  for n,est,se in zip(names,joint*f[s],np.sqrt(rInv.diagonal())*f[s]):
   print(n,round(est,4),round(se,4),f'{2*norm.sf(abs(est/se)):.4g}');
 print('matched regional SNPs',len(keys),'variable in LD panel',sum(norms>0))
# Conditional scan on the lead and reported coding variants. Use published beta/SE, not a mix with score P.
# Sensitivity: compare P1104A with directly observed nearby high-LD tags in EUR and FIN.
for lab in ('FIN','other_EUR','EUR'):
 c=colsel[lab]; Z=X[:,c].copy(); Z-=Z.mean(1)[:,None]; ns=np.linalg.norm(Z,axis=1); Z/=np.maximum(ns[:,None],1e-20)
 dat=fg.loc[keys]; z=dat.beta.to_numpy()/dat.sebeta.to_numpy();
 for rs in ['rs74956615','rs144309607','rs75407602','rs11085725']:
  i=ti[0]; j=np.flatnonzero(dat.rsids.to_numpy()==rs)[0]; r=float(np.dot(Z[i],Z[j]));
  if 1-abs(r)<1e-5: print('P1104A vs',lab,rs,'indistinguishable in panel');continue
  s=np.sqrt(1-r*r); v1=(z[i]-r*z[j])/s; v2=(z[j]-r*z[i])/s
  print('P1104A vs',lab,rs,'signed LD',round(r,3),'P1104A conditioned P',f'{2*norm.sf(abs(v1)):.3g}','tag conditioned P',f'{2*norm.sf(abs(v2)):.3g}')
 # Full matched-window test: reports residual alternatives; omit monomorphic and near-complete collinearity cases.
 tests=Z@Z[ti].T; R=tests[ti,:]; znew=z-tests@np.linalg.solve(R,z[ti]); var_res=1-np.einsum('ij,ji->i',tests,np.linalg.solve(R,tests.T));
 p=np.full(len(z),np.nan); mask=(ns>0)&(var_res>.05); p[mask]=2*norm.sf(abs(znew[mask])/np.sqrt(var_res[mask]));
 res=dat.assign(panel_AF=X[:,c].mean(1),conditional_p=p); print(lab,'strongest residual signals (MAC>=10, 5% residual variance):\n',res[(res.panel_AF.between(10/Z.shape[1],1-10/Z.shape[1]))].nsmallest(5,'conditional_p')[['rsids','nearest_genes','pval','conditional_p']].to_string())
