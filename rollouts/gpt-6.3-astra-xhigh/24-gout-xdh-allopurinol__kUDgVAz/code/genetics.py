from ranges import *
from Bio import SeqIO
from Bio.Seq import Seq
import numpy as np,pandas as pd
from scipy.stats import chi2,binomtest
lift=LiftOver(str(raw/'hg19ToHg38.over.chain.gz'))
seq=SeqIO.read(raw/'cds.fa','fasta').seq;prot=SeqIO.read(raw/'P47989.fasta','fasta').seq
mp=json.load(open(raw/'exons.json'))['mappings'];coords=[x for j in mp if j.get('strand')==-1 for x in range(j['end'],j['start']-1,-1)];print('cds',len(seq),'mapped bases',len(coords),'aa',len(prot),'matches',sum(x==y for x,y in zip(seq.translate(),prot)))
def coding(row):
 if row.pos not in coords:return '-'
 k=coords.index(row.pos);a=k//3*3;orig=seq[a:a+3];assert seq[k]==str(Seq(row.ref).complement()),(k,row)
 alt=seq[a:k]+Seq(row.alt).complement()+seq[k+1:a+3];return str(orig.translate())+str(1+a//3)+str(alt.translate())
leads=[]
for g in names:
 a=pd.read_table(raw/('urate_'+g+'.tsv.gz')); b=pd.read_table(raw/('gout_'+g+'.tsv.gz'))
 a=a[(a.low_confidence_EUR==False)&(a.ref.str.len()==1)&(a.alt.str.len()==1)&a.beta_EUR.notna()].sort_values('neglog10_pval_EUR',ascending=False)
 def conv(r):
  u=lift.convert_coordinate('chr'+str(r.chr),r.pos-1)
  if len(u)!=1 or u[0][0]!='chr'+str(r.chr):return (0,'','')
  return (u[0][1]+1,*[str(Seq(x).complement()) if u[0][2]=='-' else x for x in [r.ref,r.alt]])
 a[['p38','r38','a38']]=[conv(r) for r in a.itertuples()];a['gene']=g
 a=a.merge(b.rename(columns={'pos':'p38','ref':'r38','alt':'a38'}),on=['p38','r38','a38'],how='left',validate='m:1');a['OR']=np.exp(a.beta);a['lower']=np.exp(a.beta-1.96*a.sebeta);a['upper']=np.exp(a.beta+1.96*a.sebeta)
 if g=='XDH':
  a['coding']=[coding(r) for r in a.itertuples()]; cols='pos ref alt coding p38 rsids af_EUR beta_EUR se_EUR neglog10_pval_EUR af_alt beta sebeta pval OR lower upper'.split();print(len(a),'XDH filtered, top and coding'); print(a[(a.index<5)|(a.coding!='-')][cols].head(16).to_string(index=False));a[cols].to_csv('tables/XDH.tsv',sep='\t',index=False)
  print('gout lead in region',b.nsmallest(1,'pval').to_string(index=False));continue
 eligible=a[a.af_EUR.between(.01,.99)&(a.neglog10_pval_EUR>-np.log10(5e-8))&a.beta.notna()&((a.af_EUR-a.af_alt).abs()<.15)&~(a.ref+a.alt).isin(['TA','AT','GC','CG'])]
 if len(eligible):leads.append(eligible.iloc[0]);
 else:print('missing',g)
d=pd.DataFrame(leads).reset_index(drop=True);d['F']=(d.beta_EUR/d.se_EUR)**2;d['ratio']=d.beta/d.beta_EUR
cc='gene pos ref alt p38 r38 a38 rsids af_EUR af_alt beta_EUR se_EUR beta sebeta pval F ratio'.split(); print(d[cc].to_string(index=False));d[cc].to_csv('tables/instruments.tsv',sep='\t',index=False)
print('positive ratios',sum(d.ratio>0),len(d),'two-sided sign',binomtest(sum(d.ratio>0),len(d)).pvalue)
def ivw(d,label):
 w=1/d.sebeta**2;x=d.beta_EUR;y=d.beta;den=(w*x*x).sum();theta=(w*x*y).sum()/den;q=(w*(y-x*theta)**2).sum();df=len(d)-1;se=np.sqrt(max(q/df,1)/den);print(label,'log OR, REse, Q, df, pHet, OR + 95%',theta,se,q,df,chi2.sf(q,df),np.exp([theta,theta-1.96*se,theta+1.96*se]));return theta
ivw(d,'all');print('median ratio',np.median(d.ratio));ivw(d[~d.gene.isin(['SLC2A9','ABCG2'])],'exclude two'); print('leave one out range',np.exp(np.percentile([ivw(d.drop(i),'no '+r.gene) for i,r in d.iterrows()],[0,100])))
