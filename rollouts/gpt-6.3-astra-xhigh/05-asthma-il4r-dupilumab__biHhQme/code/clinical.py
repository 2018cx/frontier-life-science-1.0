from meta import base
import numpy as np, json
from scipy.stats import norm
for trial in ['quest','venture']:
 d=json.load(open(base/(trial+'.json')))['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'];print(trial, json.load(open(base/(trial+'_design.json')))['protocolSection']['designModule']);results={}
 for i in ([0,5,7,1] if trial=='quest' else [0,7]):
  a=d[i];tab=a['classes'][-1];g=a['groups'];D={x['groupId']:int(x['value']) for x in tab.get('denoms',a['denoms'])[0]['counts']};v={x['groupId']:x for x in tab['categories'][0]['measurements']};print(a['title'],a.get('dispersionType'))
  for j in range(0,len(g),2):
   key=[x['id'] for x in g[j:j+2]];m=[v[k] for k in key];n=[D[k] for k in key];vals=np.array([float(t['value']) for t in m]);print([x['title'] for x in g[j:j+2]],n,vals,end=' ')
   if a['dispersionType'].startswith('95'):
    ses=np.array([np.log(float(t['upperLimit'])/float(t['lowerLimit']))/3.92 for t in m]);se=np.linalg.norm(ses);lr=np.log(vals[1]/vals[0]);results[i,j]=(lr,se);print('ratio & approximate 95%',np.exp([lr,lr-1.96*se,lr+1.96*se]),'diff',vals[1]-vals[0])
   else:
    s=np.array([float(t['spread']) for t in m]);se=np.linalg.norm(s/np.sqrt(n) if a['dispersionType']=='Standard Deviation' else s);y=vals[1]-vals[0];print('diff and approximate 95%',y,y-1.96*se,y+1.96*se)
 if trial=='quest':
  for j in [0,2]:
   hi,s1=results[5,j];lo,s2=results[7,j];se=np.hypot(s1,s2);print('high/low ratio of ratios, approximate CI',j,np.exp([hi-lo,hi-lo-1.96*se,hi-lo+1.96*se]))
