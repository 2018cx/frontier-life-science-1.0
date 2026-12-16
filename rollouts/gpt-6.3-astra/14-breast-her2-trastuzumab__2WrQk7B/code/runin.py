import pandas as pd,numpy as np,gzip,csv,scipy.stats as st
panel='MKI67 TOP2A CCNB1 BIRC5 CDC20 AURKA MYBL2 CENPF'.split();ctrl='EPCAM KRT8 KRT18 KRT19'.split();other=['ERBB2','GRB7','PTPRC','CD3D'];mp={r[0]:r[2] for r in csv.reader(gzip.open('pl2.gz','rt'),delimiter='\t') if len(r)>2 and r[2] in panel+ctrl+other};rows=[];z={}
for r in csv.reader(gzip.open('trio.gz','rt'),delimiter='\t'):
 if not r:continue
 if r[0]=='!Sample_title':titles=r[1:]
 if r[0]=='!Sample_characteristics_ch2':rows.append(r[1:])
 if r[0]=='ID_REF':ids=r[1:];d=pd.DataFrame([dict(v.split(': ',1) for v in x if ': ' in v) for x in zip(*rows)],index=ids);d['title']=titles
 if r[0] in mp:z[r[0]]=pd.to_numeric(pd.Series(r[1:],index=ids),errors='coerce')
x=pd.DataFrame(z).T.groupby(mp).median().T.join(d);print(x.groupby(['sample type','treatment group']).size());print(x.columns);x=x[x['sample type'].str.startswith('after')].copy();print(x.title.sample(5,random_state=2));print(x.isna().sum());x['cycle']=x[panel].median(axis=1);x['epi']=x[ctrl].median(axis=1);x['adjust']=x.cycle-x.epi;x.to_csv('paired.csv');
for k,y in x.groupby('treatment group'):
 print(k,len(y));
 for g in ['MKI67','cycle','epi','adjust','ERBB2','PTPRC']:
  a=y[g].dropna();print(g,len(a),a.median(),(a<0).sum(),st.wilcoxon(a).pvalue)
