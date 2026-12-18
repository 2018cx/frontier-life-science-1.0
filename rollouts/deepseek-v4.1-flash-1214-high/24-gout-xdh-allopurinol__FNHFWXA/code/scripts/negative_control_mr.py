import pysam,pandas as pd,numpy as np
from scipy.stats import norm,chi2
D=pd.read_csv('/app/analysis/out/urate_gout_regional_instruments.tsv',sep='\t')
ph='T2D';base='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/'
u=base+'finngen_R12_'+ph+'.gz';t=pysam.TabixFile(u,index=u+'.tbi')
rows=[]
for _,r in D.iterrows():
 for l in t.fetch(str(4 if r.region=='SLC2A9' else 0),0,0):pass
# derive chromosome from region manually from source log via variant IDs not stored; map positions by querying each chromosome would be expensive. use known list
chroms={'SLC2A9':'4','ABCG2':'4','SLC22A12_SLC22A11':'11','SLC17A3':'6','GCKR':'2','PDZK1':'1','HNF4A':'20','MLXIPL':'7'}
for _,r in D.iterrows():
 ch=chroms[r.region];p=int(r.gout_pos);found=None
 for l in t.fetch(ch,p-1,p+1):
  x=l.split('\t');pos=int(x[1]);ref=x[2];alt=x[3]
  if pos==p and {ref,alt}=={r.ref,r.alt}:
   found={'ref':ref,'alt':alt,'beta':float(x[8]),'se':float(x[9]),'p':float(x[6])};break
 if found:
  sign=1 if (found['ref'],found['alt'])==(r.ref,r.alt) else -1
  rows.append({**r.to_dict(),'control_beta':sign*found['beta'],'control_se':found['se'],'control_p':found['p']})
C=pd.DataFrame(rows)
w=C.urate_beta**2/C.control_se**2
b=float(np.sum(w*C.control_beta/C.urate_beta)/np.sum(w));se=float(np.sqrt(1/np.sum(w)))
Q=float(np.sum(w*(C.control_beta/C.urate_beta-b)**2));df=len(C)-1;tau2=max(0,(Q-df)/(np.sum(w)-np.sum(w*w)/np.sum(w)));ser=float(np.sqrt(1/np.sum(w)+tau2))
print(C[['region','rsid','urate_beta','control_beta','control_se','control_p']].to_string(index=False))
print(f'T2D IVW fixed={b:.4g} se={se:.4g} p={2*norm.sf(abs(b/se)):.4g}; random se={ser:.4g} p={2*norm.sf(abs(b/ser)):.4g}; Q={Q:.2f} phet={chi2.sf(Q,df):.4g}')
C.to_csv('/app/analysis/out/urate_t2d_negative_control.tsv',sep='\t',index=False)
