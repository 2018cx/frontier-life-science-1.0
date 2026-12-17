from airway import *
from itertools import combinations
from scipy.stats import mannwhitneyu
# Freeze the discovery sets on the stimulation data only
sets=signature();a,m=load('37693','6947');y=scores(a,sets);print(y);print(m.agent)
for k in y:
 w=y[k].values;d=w[4:].mean()-w[:4].mean();ref=[2*(w[list(i)].mean()-w.mean()) for i in combinations(range(8),4)];print('GSE37693',k,d,'exact two-sided P',np.mean(np.abs(ref)>=abs(d)-1e-10))
# robustness of asthma expression associations to exclusion of traditional labels and to matched gene set selection
rng=np.random.default_rng(89)
for n,gpl in [('67472','16311'),('4302','570')]:
 a,m=load(n,gpl);E=None
 if n=='4302':
  m=m[m['sample type'].isin(['Healthy control','Asthmatic at baseline'])];a=a.loc[m.index];x=m['sample type'].str.startswith('Asthmatic')
 else:
  x=m['disease state']=='asthma';E=pd.DataFrame(dict(age=m.age.astype(float),sex=(m.gender=='male')))
 u,d=sets['shared'];markers=['CLCA1','SERPINB2','POSTN'];s=scores(a,dict(trim=([i for i in u if i not in markers],[i for i in d if i not in markers]),**sets));show('exclude markers '+n,regress(s.trim,x,E));show('paired shared minus IFNg '+n,regress(s.shared-s.IFNg,x,E))
 # competitive null: match mean-expression decile, sample without replacement; restandardise each score, project out covariates
 bins=pd.qcut(a.mean(),10,labels=False);z=((a-a.mean())/a.std()).fillna(0).T;groups=[]
 for i in range(10):
  pool=bins.index[bins==i];groups.append((z.index.get_indexer(pool),len(pool.intersection(u)),len(pool.intersection(d))))
 X=np.asarray(x,float);Z=np.ones((len(X),1));
 if E is not None:Z=np.c_[Z,E.to_numpy(float)]
 X-=Z@np.linalg.lstsq(Z,X,rcond=None)[0];X/=np.dot(X,X);obs=s.shared@X;null=[]
 for rep in range(20):
  up=down=0
  for ids,nu,nd in groups:
   draw=np.array([rng.choice(ids,nu+nd,replace=False) for _ in range(100)]);up=up+z.values[draw[:,:nu]].sum(1);down=down+z.values[draw[:,nu:]].sum(1)
  w=up/len(a.columns.intersection(u))-down/len(a.columns.intersection(d));null.extend(w@X/w.std(1,ddof=1))
 print(n,'obs',obs,'matched null n',len(null),'95%',np.quantile(null,[.025,.975]),'exceedances',np.sum(np.abs(null)>=abs(obs)), 'empirical', (1+np.sum(np.abs(null)>=abs(obs)))/(len(null)+1))
# Th2 readout control: each high/low library normalized separately against nontargeting; collapse across technical and biological samples per guide
c=pd.read_table(base/'GSE329569_read_counts.txt.gz');L=[]
for i in range(1,5):
 s=f'Sample{i}';v=np.log2((c[s+'high']+.5)/(c[s+'low']+.5));L.append(v-v[c.gene=='nontargeting'].median())
w=pd.DataFrame(L).T;v=w.median(axis=1);print('IL4R present?',sum(c.gene=='IL4R'))
for symbol in ['nontargeting','IL13','GATA3']:
 i=c.gene==symbol;print('Th2',symbol,i.sum(),'median by sample',w[i].median().values,'median over guides',v[i].median(),'lower than zero',sum(v[i]<0))
