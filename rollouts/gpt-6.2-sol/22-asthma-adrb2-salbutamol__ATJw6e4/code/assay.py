import csv,re,json
import numpy as np
from scipy.optimize import curve_fit
from pathlib import Path
p=Path('data/raw')
rows=[]
for fname in ['sidcsv1963593_both','controls1963593']:
 rows+= [r for r in csv.DictReader((p/fname).open()) if r['PUBCHEM_SID'].isdigit()]

def hill(c,b,t,logec,h):
 return b+(t-b)/(1+10**((logec-np.log10(c))*h))
all_points=[]; fits=[]
for r in rows:
 sid,cid=r['PUBCHEM_SID'],r['PUBCHEM_CID']; print('SID',sid,'CID',cid)
 for i in range(1,4):
  pts=sorted((float(m[1]),float(v)) for k,v in r.items() if v and (m:=re.fullmatch(rf'Ratio-Activity at ([\d.]+) uM-Replicate_{i}',k)))
  all_points.extend((sid,cid,i,d,y) for d,y in pts)
  if len(pts)<5: print(i,'n=',len(pts)); continue
  x,y=np.array(pts).T; print('rep',i,'n',len(x),'range uM',x.min(),x.max(),'low/high medians',round(np.median(y[:3]),1),round(np.median(y[-3:]),1),end=' ')
  if cid!='6167':
   lo=[-80,0,-5,.1]; hi=[50,200,1,5]
   par,_=curve_fit(hill,x,y,p0=[0,90,-1,1],bounds=(lo,hi)); pred=hill(x,*par); r2=1-np.sum((y-pred)**2)/np.sum((y-y.mean())**2)
   keep=x<=3.267
   fit_s,_=curve_fit(hill,x[keep],y[keep],p0=[0,90,-1,1],bounds=(lo,hi));
   fits.append([sid,cid,i,10**par[2],r2,*par[[0,1,3]],10**fit_s[2]])
   print('AC50 uM %.4f; R2 %.3f; top %.1f; <=3.267 uM refit AC50 %.4f'%(10**par[2],r2,par[1],10**fit_s[2]))
  else: print('min,max',y.min(),y.max())
for name,columns,records in [('tox21_points',['SID','CID','replicate','uM','ratio_response'],all_points),('tox21_fits',['SID','CID','replicate','AC50_uM','R2','bottom','top','Hill','AC50_uM_truncated'],fits)]:
 with open(f'analysis/tables/{name}.csv','w') as f: w=csv.writer(f); w.writerow(columns); w.writerows(records)
for col in [3,8]:
 vals=[r[col] for r in fits if r[1]=='2083'];print('Salbutamol fitted AC50 nM: median, min, max',np.round(1000*np.array([np.median(vals),min(vals),max(vals)]),1))
q=json.load(open(p/'v1963593'))['Record'];print('source',[(i['SourceName'],i.get('SourceID')) for i in q['Reference']]);
with open(p/'sidcsv1963593_both') as f:
 for r in csv.DictReader(f):
  if r['PUBCHEM_RESULT_TAG']=='RESULT_DESCR':print('response column definition:',r['Ratio-Activity at 0.068 uM-Replicate_1']);break
