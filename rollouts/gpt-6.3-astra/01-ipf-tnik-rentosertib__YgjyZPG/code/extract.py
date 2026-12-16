import pandas as pd,numpy as np,gzip,csv,re,os
G='TNIK COL1A1 COL3A1 POSTN ACTA2 FN1 SERPINE1 DCN LUM PTPRC EPCAM PECAM1 GAPDH RPLP0'.split()
def read(f):return gzip.open(f,'rt',errors='replace') if f.endswith('.gz') else open(f,errors='replace')
for id,p in [('32537',6244),('110147',6244),('47460.14550',14550),('47460.6480',6480),('53845',6480),('24206',570),('129164',17586),('135065',15207)]:
 p=str(p);an=p+('.annot.gz' if p in ['570','6244'] else '.txt');m={}
 if not os.path.exists(an):continue
 for l in read(an):
  v=l.strip().split('\t');j=2 if 'annot' in an else 7 if p=='17586' else 16 if p=='15207' else 6
  if len(v)<=j:continue
  g=v[j] if j!=7 else (v[j]+' // ').split(' // ')[1]
  if g in G:m[v[0]]=g
 a=read(id+'.gz');rows=[]
 for v in csv.reader(a,delimiter='\t'):
  if not v:continue
  if v[0]=='!Sample_title': t=v[1:]
  if v[0]=='!Sample_data_processing':print(id,v[1][:320])
  if v[0]=='!Sample_characteristics_ch1':rows.append(v[1:])
  if v[0]=='ID_REF':cols=v[1:];break
 d=pd.DataFrame([dict(x.split(': ',1) for x in r if ': ' in x) for r in zip(*rows)],index=cols);d['title']=t
 z={}
 for l in a:
  k,*v=l.rstrip('\n').split('\t');k=k.strip('"')
  if k in m:z[k]=pd.to_numeric(v,errors='coerce')
 if not z:print('missing',id,l[:30]);continue
 x=pd.DataFrame(z,index=cols);print(id,x.shape,np.nanpercentile(x,[0,50,100]),{k:d[k].unique().tolist() for k in d if k in ['final diagnosis','disease state','ild subtype','diagnosis','smoker?','treatment','phenotype']},[k for k in x if m[k]=='TNIK'])
 for g in G:
  u=[k for k in x if m[k]==g]
  if u:d[g]=x[u].mean(axis=1)
 for k in x:
  if m[k]=='TNIK':d['P'+k]=x[k]
 d.to_csv(id+'.csv')
