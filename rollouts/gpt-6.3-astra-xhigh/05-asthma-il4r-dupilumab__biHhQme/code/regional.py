from meta import base
from gwas import traits
from pathlib import Path
from pyliftover import LiftOver
from scipy.special import logsumexp
from scipy.stats import norm
import pandas as pd,numpy as np
K=['pos','ref','alt']; gene='ENSG00000077238'
def kg():
 path=Path('tables/LD.npz')
 if not path.exists():
  samples=(base/'kgheader').read_text().strip().split('\t')[9:];p=pd.read_table(base/'kgpanel',usecols=[0,1,2]).set_index('sample').reindex(samples);ii=np.where(p.super_pop=='EUR')[0];geno={}
  with open(base/'kg16.region','rb') as h:
   for l in h:
    if l.startswith(b'chr16'):
     s=l.strip().split(b'\t',9);g=s[9];
     if len(g)!=4*len(samples)-1 or s[6]!=b'PASS':continue
     g=np.frombuffer(g,np.uint8);x=(g[ii*4]+g[ii*4+2]-96).astype(int);
     if (x>2).any() or not np.std(x):continue
     geno[s[2].decode()]=x
  np.savez(path,g=np.array(list(geno.values())),v=list(geno),pop=p.iloc[ii]['pop'].values.astype(str))
 d=np.load(path);return pd.DataFrame(d['g'].T,columns=d['v']),d['pop']
def vk(d):return '16:'+d.pos.astype(str)+':'+d.ref+':'+d.alt

def uk(ph):
 from io import StringIO
 f='tables/'+ph+'.tsv'; header=(base/(ph+'.header')).read_text().split('\t');d=pd.read_table(f,names=header);d=d[d.low_confidence_EUR==False].copy();lo=LiftOver(str(base/'chain.gz'))
 def lift(pos):
  x=lo.convert_coordinate('chr16',int(pos)-1);return x[0][1]+1 if len(x)==1 and x[0][0]=='chr16' and x[0][2]=='+' else np.nan
 d['pos37']=d.pos;d['pos']=d.pos.map(lift);d=d.dropna(subset=['pos','beta_EUR','se_EUR']);d['pos']=d.pos.astype(int);d['pval']=10.**(-d.neglog10_pval_EUR);d=d.rename(columns={'beta_EUR':'beta','se_EUR':'sebeta','af_controls_EUR':'af_alt'});return d[d.pos.between(27090000,27590000)].copy()
def qtl(n):
 q=pd.read_table('tables/QTD%06d.tsv'%n,skiprows=3,names='id chr pos ref alt variant n maf p b s t ac an r2 obj gene tpm rs'.split());return q.drop_duplicates(['id']+K)
def abf(b,s,w):
 v=s**2;r=w*w/(w*w+v);return .5*(np.log1p(-r)+r*(b/s)**2)
def coloc(x,y,p12=1e-5):
 a,b,c=logsumexp(x),logsumexp(y),logsumexp(x+y);z=[0,a+np.log(1e-4),b+np.log(1e-4),a+b+np.log(max(1-np.exp(c-a-b),1e-100))+np.log(1e-8),c+np.log(p12)];return np.exp(z-logsumexp(z))
if __name__=='__main__':
 G,pop=kg();print('LD sample',G.shape,pd.Series(pop).value_counts().to_dict());print(G.loc[:,G.columns.str.contains('27344903|27345346|27344882|27333888')].agg(['mean','std']))
 uks=['icd10-J45-both_sexes','categorical-20002-both_sexes-1111'];D={t:pd.read_table('tables/'+t+'.tsv') for t in traits[:4]}
 for ph in uks:
  d=uk(ph); D[ph]=d;d.to_csv('tables/'+ph+'.38.tsv',sep='\t',index=False);print(ph,len(d),d.nsmallest(1,'pval')[K+['beta','sebeta','pval']]);print(d[d.pos.isin([27344903,27345346,27344882,27333888,27320573,27265735])][K+['pos37','beta','sebeta','pval','af_alt']].to_string(index=False))
 Q=[271,454,668,356,608,613];out=[];toc=[];near=[];lead=[]
 for n in Q:
  q=qtl(n);e=q[q.id==gene];print(n,len(e),'A82T?',len(e[e.pos==27344903]),'top',e.loc[e.p.idxmin(),['pos','b','s','p','rs']].to_list());lead.append(e.loc[e.p.idxmin(),'pos'])
  for tr,d in D.items():
   m=d.merge(q,on=K);m=m[(m.maf>.01)&(m.af_alt.between(.01,.99))&(m.s>0)&(m.sebeta>0)&(m.ac/m.an-m.af_alt).abs().lt(.20)]
   for k,a in m.groupby('id'):
    if len(a)<80:continue
    x=abf(a.beta,a.sebeta,.20);y=abf(a.b,a.s,.15);pp=coloc(x,y);t=a.loc[y.idxmax()];near.append([tr,n,k,len(a),t.pos,t.p,pp[3],pp[4]])
    if k!=gene:continue
    for _,row in a[a.pos.isin([27344903,27345346,27344882,27333888,27320573,27265735,27313559])].iterrows():toc.append([tr,n,row.pos,row.rsids if 'rsids' in row else '',row.ref,row.alt,row.p,row.b,row.s,row.pval,row.beta,row.sebeta,row.af_alt,row.ac/row.an])
    out.append([tr,n,len(a),a.loc[x.idxmax(),'pos'],t.pos,t.p,t.b,t.s,t.beta,t.sebeta,t.pval,(t.b/t.s)**2,*pp,coloc(x,y,1e-6)[4],coloc(x,y,1e-7)[4]])
 for name,ls,cols in [('neighbors',near,'trait Q gene n topQ p H3 H4'),('joint',toc,'trait Q pos name ref alt pq b s pg beta se fg fq'),('coloc',out,'trait Q n topG topQ pq b s beta se pg F H0 H1 H2 H3 H4 tight tighter')]:
  frame=pd.DataFrame(ls,columns=cols.split());frame.to_csv('tables/'+name+'.tsv',sep='\t',index=False)
 m=frame[frame.trait.isin([traits[0],traits[1],uks[1]])];print(m.drop(columns=['H0','H2']).round(5).to_string(index=False))
 ix=[x for x in G if int(x.split(':')[1]) in lead+[27344903,27345346,27344882,27333888] and G[x].mean()>.01];print('EUR dosage r',G[ix].corr().round(2).to_string())
