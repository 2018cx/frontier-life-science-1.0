import numpy as np,pandas as pd,gzip,re
from pyliftover import LiftOver
from scipy.special import logsumexp
from scipy.stats import norm
from pathlib import Path
T=Path('analysis/tables'); LO=LiftOver(gzip.open('data/raw/chain','rb')); LO2=None
KEY=['pos','ref','alt']; start,end=41866916,41930551

def fin(name,s):
 a=pd.read_csv(T/(name+'.tsv'),sep='\t');a=a.drop(columns='#chrom');a['maf']=np.minimum(a.af_alt,1-a.af_alt);return a.rename(columns={k:k+'_'+s for k in a if k not in KEY})
f=fin('FIN_LDL','F');a=fin('I9_CORATHER','A');c=fin('I9_CHD','C'); x=f.merge(a,on=KEY,validate='1:1').merge(c,on=KEY,validate='1:1');

def lift(v):
 t=LO.convert_coordinate('chr17',int(v)-1);return t[0][1]+1 if t and len(t)==1 and t[0][0]=='chr17' and t[0][2]=='+' else -1
p=pd.read_csv(T/'GLGC2013.tsv',sep='\t');p['pos37']=p.SNP_hg19.str.split(':').str[-1].astype(int);p['pos']=p.pos37.map(lift); p.A1=p.A1.str.upper();p.A2=p.A2.str.upper();p=p[p.A1.str.len().eq(1)&p.A2.str.len().eq(1)].copy()
p['allele_sig']=p.apply(lambda z:''.join(sorted([z.A1,z.A2])),axis=1);x['allele_sig']=x.apply(lambda z:''.join(sorted([z.ref,z.alt])),axis=1)
y=x.merge(p,on=['pos','allele_sig']);print('GLGC coordinate allele matches',len(y),'including ambiguous SNPs',sum(y.allele_sig.isin(['AT','CG']))); y=y[~y.allele_sig.isin(['AT','CG'])].copy();y=y[~y.duplicated('pos',keep=False)&(y.maf_F>=.01)]; y['beta_G']=np.where(y.A1.eq(y.alt),y.beta,-y.beta);y['pval_G']=y['P-value'];y['sebeta_G']=y.se
for t in [x,y]:t['is_ACLY']=t.pos.between(start,end)
print('matched FIN endpoints',len(x),'GLGC unambiguous MAF pass',len(y),'in ACLY',y.is_ACLY.sum())
outs=[*KEY,'rsids_A','nearest_genes_A']+[k+'_'+s for s in 'FGAC' for k in ['beta','sebeta','pval']]+['maf_F','maf_A']
for locus in ['gene','100kb','500kb','1Mb']:
 left,right={'gene':(start,end),'100kb':(start-100000,end+100000),'500kb':(start-500000,end+500000),'1Mb':(start-1000000,end+1000000)}[locus]
 z=x[x.pos.between(left,right)&x.maf_F.ge(.01)&x.maf_A.ge(.01)&x.maf_C.ge(.01)];print('\n',locus,'n',len(z));print(z.loc[[z['pval_'+s].idxmin() for s in 'FAC'],[k for k in outs if k in z]].to_string(index=False));
 # Wakefield approximate BFs, coloc H0,H1,H2,H3,H4. Single causal variant per trait.
 def abf(b,v,W):return .5*(np.log(v/(v+W))+b*b/v*(W/(v+W)))
 for t in ('A','C'):
  b1=abf(z.beta_F,z.sebeta_F**2,.04); b2=abf(z['beta_'+t],z['sebeta_'+t]**2,.04)
  s1,s2,s4=logsumexp(b1),logsumexp(b2),logsumexp(b1+b2);s3=s1+s2+np.log1p(-np.exp(s4-s1-s2));print('ABF',locus,'F',t,[(p12, np.round(np.exp(logs-logsumexp(logs)),5).tolist()) for p12 in (1e-6,1e-5,1e-4) for logs in [np.array([0,np.log(1e-4)+s1,np.log(1e-4)+s2,np.log(1e-8)+s3,np.log(p12)+s4])]])
print('\nexternal LDL strongest within ACLY and FinnGen lookup');print(y[y.is_ACLY].sort_values('pval_G').head(8)[[k for k in outs if k in y]+['rsid','N']].to_string(index=False))
print('\nLDL lead frequency and signed coronary estimates within ±100kb');print(x[x.pos.between(start-100000,end+100000)&x.maf_F.ge(.01)].nsmallest(8,'pval_F')[[k for k in outs if k in x]].to_string(index=False))
y.to_csv(T/'GLGC_harmonized.tsv',sep='\t',index=False)
# Measured LD via genotype dosages in unrelated-reference sample panel; positions and alleles verified against the reference VCF.
panel=pd.read_csv('data/raw/panel2',sep='\t'); pop=dict(zip(panel['sample'],panel['pop'])); sup=dict(zip(panel['sample'],panel['super_pop'])); sel=x[(x.pos.between(start-100000,end+100000))&x.maf_F.ge(.01)&x.ref.str.len().eq(1)&x.alt.str.len().eq(1)].copy();
# Read only necessary genotypes; unify exact alleles by map and keep finite variants.
needed=set(sel[KEY].itertuples(index=False,name=None)); gen={}; finidx=[]; euridx=[]
with (gzip.open(T/'chr17.tsv.gz','rt') if (T/'chr17.tsv.gz').exists() else open(T/'chr17.tsv')) as v:
 for line in v:
  if line.startswith('#CHROM'):
   sam=line.rstrip().split('\t')[9:];finidx=[i for i,s in enumerate(sam) if pop.get(s)=='FIN'];euridx=[i for i,s in enumerate(sam) if sup.get(s)=='EUR' and pop.get(s)!='FIN'];continue
  if line.startswith('#'):continue
  a=line.split('\t',9); k=(lift(a[1]),a[3],a[4]);
  if k not in needed:continue
  g=a[9].rstrip().split('\t'); gen[k]=np.array([t[0].count('1')+t[2].count('1') if t[:1] in '01' and t[2:3] in '01' else np.nan for t in g])
print('reference samples FIN/non-FIN EUR',len(finidx),len(euridx),'allele exact lookup',len(gen),'of',len(needed));

def r2(g,h,idx):
 gg=g[idx];hh=h[idx];ok=np.isfinite(gg)&np.isfinite(hh);gg=gg[ok];hh=hh[ok];return (np.corrcoef(gg,hh)[0,1]**2) if np.std(gg)>0 and np.std(hh)>0 else np.nan
z=sel[sel.apply(lambda row:tuple(row[k] for k in KEY) in gen,axis=1)].copy();
lead=[]
for name,col in [('FIN LDL','pval_F'),('coronary atherosclerosis','pval_A'),('major CHD','pval_C')]:
 m=z[z.is_ACLY].nsmallest(1,col).iloc[0];lead.append((name,m));
for name,m in lead:
 print('lead SNV',name,m[outs[:5]].tolist(),[float(m[k]) for k in ['pval_F','pval_A','pval_C']])
for i,(name,m) in enumerate(lead):
 for n,h in lead[i+1:]:print('lead r2',name,n,*[r2(gen[tuple(m[k] for k in KEY)],gen[tuple(h[k] for k in KEY)],idx) for idx in [finidx,euridx]])
for w in [(start,end),(start-100000,end+100000)]:
 for thr in (.01,.05):
  cand=z[z.pos.between(*w)&z.pval_F.lt(thr)].sort_values('pval_F'); picked=[]
  for _,m in cand.iterrows():
   g=gen[tuple(m[k] for k in KEY)];
   if all( max([r2(g,h,finidx),r2(g,h,euridx)])<.10 for _,h in picked):picked.append((m,g))
  for m,g in picked: print('exploratory clumps',w,thr,m[outs[:5]].tolist(),[float(m[k]) for k in ['beta_F','sebeta_F','pval_F','beta_A','sebeta_A','pval_A','beta_C','sebeta_C','pval_C']], 'F',float((m.beta_F/m.sebeta_F)**2))
