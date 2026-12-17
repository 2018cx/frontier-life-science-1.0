from airway import *
# Train a separate species-matched signature on dust mite + IL-13 trap vs dust mite + isotype without using the IL-4R contrast.
m=load('140900-GPL13112');a=pd.read_table(base/'GSE140900_counts_1.txt.gz',index_col=0);a.columns=[x.split('.')[2] for x in a.columns];keys=m.label.str.extract(r'^(\d+)')[0];a=a[keys];a.columns=m.index
ref=a[a.min(axis=1)>=10];size=ref.div(np.exp(np.log(ref).mean(axis=1)),axis=0).median();a=np.log2(a/size+1);ids=orthology({})[1];a.index=[ids.get(str(i)) for i in a.index];a=a.groupby(level=0).mean().T
batch=keys.str.startswith('901').astype(int);b=m.antibody
D=pd.DataFrame({i:a.loc[(b=='control mIgG')&(batch==i)].mean()-a.loc[(b=='mIL13Ra2-Fc')&(batch==i)].mean() for i in [0,1]});D=D[a.mean()>4];sig={'trap':(D.min(axis=1).nlargest(40).index.tolist(),D.max(axis=1).nsmallest(40).index.tolist())};print(sig);y=scores(a,sig).trap
for c,d in [('IL4Ra Ab','control hIgG'),('IL4 Ab','control hIgG'),('no Ab','Saline (no HDM)')]:
 i=b.isin([c,d]);show(c+' - '+d,regress(y[i],b[i]==c,batch[i].to_frame()))
a,m=load('18010','1261');R=m.strain.str.contains('R576').astype(int);L=m.strain.str.contains('IL-13tg').astype(int);y=scores(a,sig).trap
print(y.groupby(m.strain).agg(['size','mean','std']));show('R x IL13',regress(y,R*L,pd.DataFrame({'R':R,'L':L})));show('tg effect Q',regress(y[R==0],L[R==0]));show('tg effect R',regress(y[R==1],L[R==1]));show('R effect with tg',regress(y[L==1],R[L==1]));show('R effect without tg',regress(y[L==0],R[L==0]));
from statsmodels.stats.multitest import multipletests
from scipy.stats import t as student
arr=[a[(L==l)&(R==r)] for l in [0,1] for r in [0,1]];V=np.array([x.var()/len(x) for x in arr]);contr=np.array([1,-1,-1,1])@np.array([x.mean() for x in arr]);df=V.sum(axis=0)**2/(V**2/np.array([len(x)-1 for x in arr])[:,None]).sum(axis=0);p=2*student.sf(abs(contr/np.sqrt(V.sum(axis=0))),df);df=pd.DataFrame(dict(difference=contr,p=p,q=multipletests(p,method='fdr_bh')[1]),index=a.columns).sort_values('p');print('genomewide GxL',len(df),sum(df.q<=.05),df.head(4));df.to_csv('tables/interaction.tsv',sep='\t')
