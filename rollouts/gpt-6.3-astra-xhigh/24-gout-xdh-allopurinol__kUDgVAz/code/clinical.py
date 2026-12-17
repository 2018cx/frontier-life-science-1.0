from checktrials import *
import numpy as np,pandas as pd, scipy.stats as st
from statsmodels.stats.proportion import confint_proportions_2indep
trials={'NCT02078219':[3],'NCT00174915':[0,3,4,5,7,9],'NCT01988402':[0,3],'NCT00325195':[0,1,2],'NCT00829829':[2],'NCT01451645':[1],'NCT02579096':[0],'NCT04772313':[0,3],'NCT02498652':[0,1,2,3,4,11,12,13],'NCT02279641':[7],'NCT02956278':[2],'NCT00175019':[11,12]}
rows=[];meta=[]
for n,ii in trials.items():
 j=json.load(open(raw/(n+'.json')));pr=j['protocolSection'];info=pr['designModule']['designInfo'];flow=j['resultsSection']['participantFlowModule'];meta.extend([n,pr['identificationModule']['briefTitle'],str(info),str(flow.get('preAssignmentDetails','')),str(flow['periods'][0]['milestones'][:2])]);
 for i in ii:
  o=outcomes(n)[i];meta.extend([str(i)+' '+o['title'],o.get('description',''),o.get('populationDescription',''),str(o['groups'])]);G={g['id']:g for g in o['groups']}
  for ci,c in enumerate(o['classes']):
   N={t['groupId']:int(t['value']) for t in c.get('denoms',o.get('denoms'))[0]['counts']}
   # period-specific override is in the population text, table-level counts are baseline
   if n=='NCT00325195' and i==2 and ci==1:
    assert '69/69/43' in o['populationDescription'];N=dict(zip(G,[69,69,43]))
   for v in c['categories']:
    for x in v['measurements']:
     a=x['groupId'];g=G[a];rows.append([n,i,ci,o['timeFrame'],c.get('title',''),a,g['title'],N[a],o['paramType'],o['unitOfMeasure'],float(x['value']),o.get('dispersionType'),float(x.get('spread',np.nan)),x.get('lowerLimit'),x.get('upperLimit')])
D=pd.DataFrame(rows,columns='trial outcome category when title id arm n type unit est dispersion spread lo hi'.split());D.to_csv('tables/trialdata.tsv',sep='\t',index=False);Path('logs/trialmeta.txt').write_text('\n'.join(meta));
def grab(n,i,k=0):return D[(D.trial==n)&(D.outcome==i)&(D.category==k)].reset_index(drop=True)
def md(n,i,a,b,k=0):
 d=grab(n,i,k);x=d.iloc[a];y=d.iloc[b];v=np.array([r.spread**2/(r.n if r.dispersion=='Standard Deviation' else 1) for r in [x,y]]);df=v.sum()**2/np.sum(v**2/(np.array([x.n,y.n])-1));delta=x.est-y.est;lo,hi=st.t.interval(.95,df,loc=delta,scale=np.sqrt(v.sum()));print(n,i,x.title,x.est,y.est,x.n,y.n,x.dispersion,'difference, CI',np.round([delta,lo,hi],4));return delta,lo,hi

def rd(n,i,a,b,k=0,counts=False):
 d=grab(n,i,k);x=d.iloc[a];y=d.iloc[b];p,q=[z.est/z.n if counts else z.est/100 for z in [x,y]];diff=p-q;ci=diff+np.array([-1,1])*1.96*np.sqrt(p*(1-p)/x.n+q*(1-q)/y.n);print(n,i,x.title,'%, n',*[round(z,3) for z in [100*p,100*q,x.n,y.n]],'RD pp + CI',np.round(100*np.r_[diff,ci],3));return (p,q,x.n,y.n)
for k in range(11):md('NCT02078219',3,4,3,k)
for i in [3,4]:md('NCT00174915',i,3,4)
for i in [0,3]:md('NCT01988402',i,0,1)
rd('NCT00174915',9,3,4);rd('NCT00829829',2,2,0);rd('NCT01451645',1,1,0);rd('NCT02579096',0,0,1,counts=True)
rd('NCT00325195',0,0,2,counts=True);rd('NCT00325195',1,0,2);early=rd('NCT00325195',2,0,2);late=rd('NCT00325195',2,0,2,1)
print('late bounds on RD pp all treated',100*((late[0]*late[2]+np.array([0,early[2]-late[2]]))/early[2]-late[1]),'early-to-late contrast change',100*((late[0]-late[1])-(early[0]-early[1])))
for i in [0,1,2]:
 r=grab('NCT04772313',3,i).iloc[0];print(r.title,r.n,r.est,'95%',np.round(st.t.interval(.95,r.n-1,loc=r.est,scale=r.spread/np.sqrt(r.n)),3))
x=grab('NCT02956278',2);N=x.n.sum();mean=sum(x.n*x.est)/N;sd=np.sqrt(sum((x.n-1)*x.spread**2+x.n*(x.est-mean)**2)/(N-1));print('oxypurinol AUC 0-24h, n mean sd',N,mean,sd,x.unit[0]);
for n in ['NCT00174915','NCT00325195','NCT02498652','NCT02279641']:
 d=D[D.trial==n];print(n,d.pivot(index=['outcome','category'],columns='id',values='est').to_string())
for c,indices in enumerate([[0,1,2,3],[4,11,12,13]]):
 d=D[(D.trial=='NCT02498652')&D.outcome.isin(indices)].pivot(index='id',columns='outcome',values='est');print('cohort',c+1,'delta 600 vs 300, and highest combo vs 300, columns emax, 24h, x, hx');print(d.iloc[[1,2,5]]-d.iloc[0]);print(grab('NCT02498652',indices[0])[['arm','n']].T)
