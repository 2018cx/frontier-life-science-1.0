import os,json,pandas as pd,numpy as np,itertools,scipy.stats as st
os.chdir(os.path.dirname(os.path.abspath(__file__)))
for f in ['ct','u1','u2','gerd']:
 d=json.load(open(f));a=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0];print(d['protocolSection']['identificationModule'],a['title']);m=a['classes'][0]['categories'][0]['measurements'];n=np.array([int(i['value']) for i in a['denoms'][0]['counts']]);v=np.array([float(i['value']) for i in m]);print([i.get('description') for i in a['groups']],v,n)
 if f=='ct':
  print(a['populationDescription']);print('pp and minutes vs placebo',v-v[-1],(v-v[-1])*2.4);sd=np.array([float(i['spread']) for i in m]);print('SD',sd,'marginal means Bonferroni 95% difference bounds',v[1]-v[2]+np.array([-1,1])*sum(sd[i]*st.t.ppf(.9875,k-1)/np.sqrt(k) for i,k in [(1,26),(2,27)]));continue
 r=v/n;print('risk',r)
 if f.startswith('u'):
  print('RD, RR, 95% log CI, Fisher',r[0]-r[1],r[0]/r[1],r[0]/r[1]*np.exp(np.array([-1,1])*1.96*np.sqrt(sum(1/v-1/n))),st.fisher_exact([v,n-v]).pvalue)
x=pd.read_excel('qpcr.xlsx',header=1,nrows=10,index_col=0).iloc[:,:14];ref=pd.read_excel('qpcr.xlsx',header=15,nrows=10,index_col=0).iloc[:,:2];print(ref);assert x.index.equals(ref.index)
for col in ['atp4a','atp4b','pgc']:
 for k in ['both',*ref.columns]:
  y=(x[col]-(ref.mean(axis=1) if k=='both' else ref[k])).values;diff=y[5:].mean()-y[:5].mean();p=np.mean([abs(2*(y[list(i)].mean()-y.mean()))>=abs(diff)-1e-8 for i in itertools.combinations(range(10),5)]);print(col,k,'KO-WT deltaCq, fold, exact p',diff,2**-diff,p)
for file in ['cell','tissue']:
 data=pd.read_csv(file+'.zip',sep='\t');z=data[data['Gene name'].isin('ATP4A ATP4B ATP1A1 ATP12A HRH2 CCKBR CHRM3 PGC MUC5AC KCNQ1 KCNE2'.split())].pivot(index='Gene name',columns=data.columns[2],values=data.columns[3]);z.to_csv('tables/'+file+'.csv');print(file,z.shape);print(z.columns[z.columns.str.contains('gastric|parietal|chief|mucous|stomach|esophagus')]);
 for gene,row in z.iterrows():print(gene,row.nlargest(2).to_dict(),row['parietal cells' if file=='cell' else 'stomach'],row.get('esophagus'),row.max()/row.nlargest(2).iloc[1] if row.nlargest(2).iloc[1] else 'NA')
