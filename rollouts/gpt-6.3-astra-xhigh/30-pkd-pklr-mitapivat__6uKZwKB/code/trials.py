from fetch import *
import json,pandas as pd,numpy as np
from scipy.stats import t,fisher_exact
from statsmodels.stats.proportion import confint_proportions_2indep

def load(n):
    d=json.load(open(raw/(n+'.json')));p=d['protocolSection'];assert p['identificationModule']['nctId']==n
    print(n,p['conditionsModule']['conditions'],p['designModule']['designInfo'],[(i['name'],i.get('otherNames')) for i in p['armsInterventionsModule']['interventions']])
    if n=='NCT03548220':print(*[s for s in p['eligibilityModule']['eligibilityCriteria'].splitlines() if 'PKLR' in s],sep='\n')
    return d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
rows=[]
for n in ['NCT04770753','NCT04770779','NCT04000165','NCT02476916','NCT03548220']:
    outcomes=load(n)
    for i,m in enumerate(outcomes):
        if n=='NCT03548220':
            if i not in [0,1,4,5,6,7]:continue
            if i==0:print(m['description'])
        elif 'ATP' not in m['title'] and 'DPG' not in m['title']:continue
        groups={r['id']:r['title'] for r in m['groups']}
        for c in m['classes']:
            denom={r['groupId']:int(r['value']) for r in c.get('denoms',m['denoms'])[0]['counts']}
            for x in c['categories'][0]['measurements']:
                g=x['groupId']; rows.append(dict(study=n,index=i,title=m['title'],time=c.get('title',m['timeFrame']),group=groups[g],n=denom[g],measure=('ATP' if 'ATP' in m['title'] else 'DPG' if 'DPG' in m['title'] else str(i)),units=m['unitOfMeasure'],stat=m['paramType'],dispersion=m.get('dispersionType'),value=float(x['value']),spread=float(x.get('spread','nan'))))
df=pd.DataFrame(rows);df.to_csv(tab/'registry.tsv',sep='\t',index=False)
# Use only arm counts and arm-level summaries; ignore any registry analyses/p-values.
out=[]
for (study,measure),d in df[df.study.str.startswith('NCT047')].groupby(['study','measure']):
    assert set(d.stat)=={'MEAN'} and set(d.dispersion)=={'Standard Deviation'}
    for time,dd in d.groupby('time',sort=False):
        r=dd.set_index('group');a=r.loc['Mitapivat'];p=r.loc['Placebo'];dif=a.value-p.value
        v=np.array([a.spread**2/a.n,p.spread**2/p.n]);dfree=v.sum()**2/(v**2/[a.n-1,p.n-1]).sum();half=t.ppf(.975,dfree)*np.sqrt(v.sum());
        if 'Day 1' in time:baseline=dif
        out.append([study,measure,time,a.units,a.n,a.value,a.spread,p.n,p.value,p.spread,dif,dif-half,dif+half,dif-baseline]);
z=pd.DataFrame(out,columns='study analyte time units nM meanM sdM nP meanP sdP diff lo95 hi95 delta'.split());z.to_csv(tab/'contrasts.tsv',sep='\t',index=False);print(z[z.time.str.contains('Pre-dose')].round(2).to_string(index=False));print('on-treatment directions (descriptive, repeated samples)',z[~z.time.str.contains('Day 1')].groupby('analyte')['diff'].agg(['size','min','max']))
print('uncontrolled studies');print(df[df.study.isin(['NCT02476916','NCT04000165'])][['study','measure','time','group','n','value','dispersion','spread']].to_string(index=False));
for i,d in df[df.study=='NCT03548220'].groupby('index'):
    a=d[d.group.str.contains('AG-348')].iloc[0];p=d[d.group.str.contains('Placebo')].iloc[0];print(a.title,a.units,a.stat,'N, value: drug',a.n,a.value,'placebo',p.n,p.value,'difference',round(a.value-p.value,5))
    if i==0:
        ka,kp=[int(round(s.value*s.n/100)) for s in [a,p]];assert all(s.value==100*k/s.n for k,s in [(ka,a),(kp,p)])
        counts=[[ka,int(a.n-ka)],[kp,int(p.n-kp)]];print('response x nonresponse',counts,'two-sided Fisher',fisher_exact(counts),'Newcombe 95%',confint_proportions_2indep(ka,a.n,kp,p.n,method='newcomb',compare='diff'))
