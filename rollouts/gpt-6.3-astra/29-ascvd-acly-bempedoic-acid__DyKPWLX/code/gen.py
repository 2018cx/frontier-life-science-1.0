from get import *
import numpy as np,pandas as pd
from scipy.stats import norm,chi2
from scipy.special import softmax
lo,hi=41866916,41930551
def read(k):
 cols=open(k+'.header').readline().split();return pd.read_table(k+'.region',names=cols,skiprows=1).iloc[:-1]
def g(k):
 d=read(k);d=d[d.base_pair_location.between(lo-200000,hi+200000)&d.effect_allele_frequency.between(.01,.99)&(d.n>800000)&(d.effect_allele.str.len()==1)&(d.other_allele.str.len()==1)].copy();d['pair']=[''.join(sorted(i)) for i in d.effect_allele+d.other_allele];return d[d.pair.isin(['AC','AG','CT','GT'])].drop_duplicates(['base_pair_location','pair'],keep=False)
l,c=g('L'),g('C');x=l.merge(c,on=['base_pair_location','pair'],suffixes=('L','C'));flip=x.effect_alleleL!=x.effect_alleleC;x.loc[flip,'betaC']*=-1;x.loc[flip,'effect_allele_frequencyC']=1-x.effect_allele_frequencyC[flip];x=x[abs(x.effect_allele_frequencyL-x.effect_allele_frequencyC)<.05].copy();x['pos']=x.base_pair_location;x['dist']=np.maximum(0,np.maximum(lo-x.pos,x.pos-hi));x=x.sort_values('p_valueL');cols='rsidL pos effect_alleleL other_alleleL effect_allele_frequencyL betaL standard_errorL p_valueL nL betaC standard_errorC p_valueC cases nC'.split();x[cols].to_csv('aligned.csv',index=False)
def coloc(a,b,w=.02,v=.05,p=1e-5):
 def bf(d,s):
  beta,se=d;r=s*s/(se**2+s*s);return np.sqrt(1-r)*np.exp(.5*r*(beta/se)**2)
 A,B=bf(a,w),bf(b,v);s=A@B;return np.round(softmax(np.log([1,1e-4*A.sum(),1e-4*B.sum(),1e-8*(A.sum()*B.sum()-s),p*s])),6)
for dist in [0,50000,200000]:
 d=x[x.dist<=dist];print(dist,len(d),d[cols].iloc[[0,d.p_valueC.argmin()]].to_string(index=False));print('coloc',coloc((d.betaL,d.standard_errorL),(d.betaC,d.standard_errorC)))
d=x[x.dist<=50000];print('sensitivity',coloc((d.betaL,d.standard_errorL),(d.betaC,d.standard_errorC),p=1e-6));print('lead OR',np.exp(d.betaC.iloc[0]+np.array([-1.96,0,1.96])*d.standard_errorC.iloc[0]),'bonf',len(d)*d.p_valueL.min())
e=read('E');print('bounds',e.position.min(),e.position.max());e=e[e.maf>=.01];m=d.merge(e,left_on='pos',right_on='position');m=m[((m.alt==m.effect_alleleL)&(m.ref==m.other_alleleL))|((m.ref==m.effect_alleleL)&(m.alt==m.other_alleleL))];m['b']=np.where(m.alt==m.effect_alleleL,m.beta,-m.beta);genes=pd.read_table('med.gct.gz',skiprows=2,usecols=[0,1]);names=dict(zip(genes.Name.str.split('.').str[0],genes.Description));rows=[]
for i,t in m.groupby('gene_id'):
 if len(t)<50:continue
 pp=coloc((t.betaL,t.standard_errorL),(t.b,t.se),v=.15);lead=t.loc[t.pvalue.idxmin()];a=t.iloc[0];rows.append([names.get(i,i),len(t),lead.rsidL,lead.pvalue,lead.p_valueL,a.rsidL,a.b,a.se,a.pvalue,*pp]);
r=pd.DataFrame(rows,columns='gene N eLead eP LDLp LDLlead eBeta eSE P H0 H1 H2 H3 H4'.split()).sort_values('H4',ascending=False);r.to_csv('liver.csv',index=False);print(len(r),r.head(5).to_string(index=False),r[r.gene=='ACLY'].to_string(index=False),sep='\n')
panel=pd.read_table('panel');eur=set(panel['sample'][panel.super_pop=='EUR']);idx=[j for j,n in enumerate(next(i for i in open('R.header') if i.startswith('#CHROM')).split()) if n in eur];print('EUR',len(idx));lookup={int(t.markername.split(':')[1].split('_')[0]):t for _,t in d.iterrows()};G={}
for line in open('R.region'):
 a=line.split('\t',5)
 if a[0]!='17' or int(a[1]) not in lookup:continue
 t=lookup[int(a[1])];
 if sorted(a[3:5])!=list(t.pair):continue
 b=line.strip().split('\t');z=np.array([int(b[j][0])+int(b[j][2]) for j in idx]);z=z if a[4]==t.effect_alleleL else 2-z
 if abs(z.mean()/2-t.effect_allele_frequencyL)<.06 and z.std()>0:G[t.pos]=z
print('LD matched',len(G));q=d[d.pos.isin(G)&(d.p_valueL<.05)];R=np.corrcoef([G[i] for i in q.pos]);print('nominal',len(q))
for threshold in [.01,.1,.3]:
 ix=[]
 for j in range(len(q)):
  if all(R[j,h]**2<threshold for h in ix):ix.append(j)
 y=q.iloc[ix];print('clump',threshold,y[cols[:8]+cols[9:12]].head(12).to_string(index=False));
 for cutoff in [.001,.05]:
  t=y[y.p_valueL<cutoff];n=len(t);a,b=t.betaL.values,t.betaC.values;S=np.outer(t.standard_errorC,t.standard_errorC)*R[np.ix_(ix[:n],ix[:n])];W=np.linalg.inv(S);est=a@W@b/(a@W@a);se=(a@W@a)**-.5;print(cutoff,n,'IVW',est,se,est+np.array([-1.96,1.96])*se,'Q', (b-a*est)@W@(b-a*est),'F',list(np.round((a/t.standard_errorL)**2,2)))
