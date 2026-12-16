import pandas as pd,numpy as np
from scipy.special import logsumexp,softmax
from pathlib import Path
P=Path('/app/data/raw');T=Path('/app/analysis/tables');G='ENSG00000077238'
ends=['J10_ASTHMA_MAIN_EXMORE','ASTHMA_ALLERG','ASTHMA_NAS','ASTHMA_CHILD_EXMORE']; eqids=['QTD000271','QTD000454','QTD000356','QTD000584']; lo,hi=27313462,27365558

def fg(n):
 d=pd.read_csv(P/(n+'.locus.tsv.gz'),sep='\t').rename(columns={'sebeta':'se','pval':'pvalue','rsids':'rsid'});return d.sort_values('pvalue').drop_duplicates(['pos','ref','alt'])
def qt(n):
 d=pd.read_csv(P/(n+'.locus.tsv.gz'),sep='\t',low_memory=False).rename(columns={'position':'pos'});return d.sort_values('pvalue').drop_duplicates(['pos','ref','alt','molecular_trait_id'])
def abf(b,s,w):
 v=s**2; r=w/(v+w);return .5*(np.log1p(-r)+r*(b/s)**2)
def coloc(x,y,p1=1e-4,p2=1e-4,p12=1e-5):
 a,b=logsumexp(x),logsumexp(y); c=logsumexp(x+y);h3=a+b+np.log1p(-min(np.exp(c-a-b),1-1e-16));return softmax([0,np.log(p1)+a,np.log(p2)+b,np.log(p1*p2)+h3,np.log(p12)+c])

def merged(q,g,k):
 a=q.merge(g,on=['pos','ref','alt'],suffixes=('_q','_g'),validate='one_to_one'); return a[a.pos.between(lo-k,hi+k)&a.maf.ge(.01)&a.af_alt.between(.01,.99)].copy()

def main():
 gs={n:fg(n) for n in ends}; qs={n:qt(n) for n in eqids};out=[]
 for n,g in gs.items():
  print(n, len(g), g[g.af_alt.between(.01,.99)].nsmallest(1,'pvalue')[['pos','ref','alt','rsid','beta','se','pvalue','af_alt']].to_dict('records'))
 print('FinnGen selected markers'); markers=['rs144651842','rs3024560','rs76715626','rs2283563','rs1805010','rs1801275','rs8060025','rs6498011','rs74630264']
 for n,g in gs.items():
  print(n);r=g[g.rsid.isin(markers)].copy();r['OR']=np.exp(r.beta);r['lower']=np.exp(r.beta-1.96*r.se);r['upper']=np.exp(r.beta+1.96*r.se);print(r[['pos','ref','alt','rsid','beta','se','pvalue','OR','lower','upper']].to_string(index=False))
 for qn,d in qs.items():
  q=d[d.gene_id.str.split('.').str[0]==G].copy();print(qn,len(q),q.molecular_trait_id.unique(), 'global observed QTL lead',q.nsmallest(1,'pvalue')[['rsid','pvalue','beta','se']].to_dict('records'));g=gs[ends[0]]
  a=merged(q,g,1_000_000);print('il4r marker data',a[a.rsid_g.isin(markers)][['rsid_g','pos','beta_q','se_q','pvalue_q','beta_g','pvalue_g']].to_string(index=False))
  for gn,g in gs.items():
   for w in [100000,250000,1000000]:
    a=merged(q,g,w);x=abf(a.beta_q,a.se_q,.15**2);y=abf(a.beta_g,a.se_g,.2**2)
    if w==250000:
     print(qn,gn,'matched',len(a),'lead Q/G',a.loc[a.pvalue_q.idxmin(),'rsid_q'],a.loc[a.pvalue_g.idxmin(),'rsid_g'],'disease top covered?',g[(g.pos.between(lo-w,hi+w))&g.af_alt.between(.01,.99)].iloc[0].rsid in a.rsid_g.values,'H0-4',np.round(coloc(x,y),5));
    for p12 in [1e-6,1e-5,1e-4]:
     hh=coloc(x,y,p12=p12);out.append([qn,gn,w,len(a),p12,*hh,hh[4]/(hh[3]+hh[4]),a.loc[(x+y).idxmax(),'rsid_g']]);
 table=pd.DataFrame(out,columns=['QTL','GWAS','padding_bp','N','p12','H0','H1','H2','H3','H4','H4_given_both','shared_best']);table.to_csv(T/'coloc.tsv',sep='\t',index=False)
 print('broad asthma range H4 across windows and prior grid');print(table[table.GWAS==ends[0]].groupby('QTL').H4.agg(['min','max']).to_string())
 print('exploratory nearby gene screen at ±250 kb; default priors and same overlap filters')
 for qn in eqids[:3]:
  ans=[]
  for qg,q in qs[qn].groupby('molecular_trait_id'):
   a=merged(q,gs[ends[0]],250000)
   if len(a)<500: continue
   x=abf(a.beta_q,a.se_q,.15**2); y=abf(a.beta_g,a.se_g,.2**2);h=coloc(x,y);ans.append((h[4],qg,a.pvalue_q.min(),a.loc[(x+y).idxmax(),'rsid_g']))
  print(qn, sorted(ans,reverse=True)[:6]);
if __name__=='__main__':main()
