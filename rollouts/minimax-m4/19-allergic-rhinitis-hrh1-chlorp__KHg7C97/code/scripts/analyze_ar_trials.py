#!/usr/bin/env python3
"""Analyze public ClinicalTrials.gov aggregate results for HRH1-binding drugs in allergic rhinitis.
No individual participant data are available; p-values are reconstructed from reported LS means/SE or 95% CIs."""
import json,re
import numpy as np,pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
RAW='/app/analysis/raw'; OUT='/app/analysis/out'
z=norm.ppf(0.975)

def meas(o,cls_idx=0):
 c=o['classes'][cls_idx]; cat=c['categories'][0]
 return {m['groupId']:m for m in cat['measurements']}
def denom(o):
 return {d['groupId']:int(d['value']) for d in o['denoms'][0]['counts']}
def se_from_measure(m,disp,n=None):
 if disp=='Standard Error': return float(m['spread'])
 if disp=='95% Confidence Interval': return (float(m['upperLimit'])-float(m['lowerLimit']))/(2*z)
 if disp=='Standard Deviation': return float(m['spread'])/np.sqrt(n)
 raise ValueError(disp)
def contrast(o,a,b,cls_idx=0):
 groups={g['id']:g['title'] for g in o['groups']}; n=denom(o); m=meas(o,cls_idx)
 ea=float(m[a]['value']); eb=float(m[b]['value'])
 sa=se_from_measure(m[a],o.get('dispersionType'),n[a]); sb=se_from_measure(m[b],o.get('dispersionType'),n[b])
 d=ea-eb; se=np.sqrt(sa**2+sb**2); p=2*norm.sf(abs(d/se))
 return dict(active=groups[a],control=groups[b],active_estimate=ea,control_estimate=eb,effect_active_minus_control=d,se=se,ci_low=d-z*se,ci_high=d+z*se,z=d/se,p_two_sided=p,n_active=n[a],n_control=n[b],dispersion=o.get('dispersionType'))

# Desloratadine randomized trials: standard 5 mg arm vs placebo where available.
rows=[]
for nct,active_group in [('NCT00405964','OG000'),('NCT00406783','OG000'),('NCT02320396','OG000'),('NCT01918033','OG000')]:
 x=json.load(open(f'{RAW}/ctgov_{nct}.json')); p=x['protocolSection']; r=x['resultsSection']
 o=[q for q in r['outcomeMeasuresModule']['outcomeMeasures'] if q['type']=='PRIMARY' and 'symptom' in q['title'].lower()][0]
 placebo=[g['id'] for g in o['groups'] if 'placebo' in g['title'].lower()][0]
 cls_idx=next(
  (i for i,c in enumerate(o['classes'])
   if ('day' in (c.get('title') or '').lower() or 'week' in (c.get('title') or '').lower())
   and 'baseline' not in (c.get('title') or '').lower()),
  len(o['classes'])-1,
 )
 c=contrast(o,active_group,placebo,cls_idx)
 c.update(nct=nct,title=p['identificationModule']['briefTitle'],outcome=o['title'],time_frame=o.get('timeFrame'),randomization=p['designModule']['designInfo']['allocation'],masking=p['designModule']['designInfo']['maskingInfo']['masking'])
 rows.append(c)
des=pd.DataFrame(rows); des.to_csv(f'{OUT}/desloratadine_AR_primary_trial_contrasts.tsv',sep='\t',index=False)
print('DESLORATADINE PRIMARY CONTRASTS (negative favors drug)')
print(des[['nct','outcome','time_frame','active_estimate','control_estimate','effect_active_minus_control','se','ci_low','ci_high','p_two_sided','n_active','n_control']].to_string(index=False))

# Fixed- and DerSimonian-Laird random-effects pooling of the four independent primary contrasts.
def pool(e,se):
 w=1/se**2; fixed=(w*e).sum()/w.sum(); fixed_se=np.sqrt(1/w.sum()); Q=(w*(e-fixed)**2).sum(); df=len(e)-1
 I2=max(0,(Q-df)/Q)*100 if Q else 0
 c=w.sum()-(w**2).sum()/w.sum(); tau2=max(0,(Q-df)/c) if c else 0
 wr=1/(se**2+tau2); random=(wr*e).sum()/wr.sum(); random_se=np.sqrt(1/wr.sum())
 return dict(k=len(e),fixed_effect=fixed,fixed_se=fixed_se,fixed_ci_low=fixed-z*fixed_se,fixed_ci_high=fixed+z*fixed_se,fixed_p=2*norm.sf(abs(fixed/fixed_se)),Q=Q,I2_percent=I2,tau2=tau2,random_effect=random,random_se=random_se,random_ci_low=random-z*random_se,random_ci_high=random+z*random_se,random_p=2*norm.sf(abs(random/random_se)))
for label,idx in [('all_four',des.index),('three_positive_trials',des[des.p_two_sided<0.05].index)]:
 q=pool(des.loc[idx,'effect_active_minus_control'].to_numpy(),des.loc[idx,'se'].to_numpy()); print('POOLED',label,q)

# NCT01918033 early secondary time points (5 mg vs placebo), using reported 95% CIs.
x=json.load(open(f'{RAW}/ctgov_NCT01918033.json')); o=[q for q in x['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'] if q['title'].startswith('Change From Baseline in Total Nasal Symptom Score') and q['type']=='SECONDARY'][0]
early=[]
for i,c in enumerate(o['classes']):
 q=contrast(o,'OG000','OG002',i); q['class_title']=c['title']; early.append(q)
early=pd.DataFrame(early); early.to_csv(f'{OUT}/NCT01918033_desloratadine_early_TNSS.tsv',sep='\t',index=False)
print('\nNCT01918033 EARLY TNSS')
print(early[['class_title','active_estimate','control_estimate','effect_active_minus_control','se','ci_low','ci_high','p_two_sided']].to_string(index=False))

# Fexofenadine/loratadine allergen-chamber trial NCT01469234.
x=json.load(open(f'{RAW}/ctgov_NCT01469234.json')); outs=x['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
def parse_minutes(title): return int(re.match(r'(\d+) minutes',title).group(1))
def parse_ns(title,ndefault):
 m=re.search(r'\(n=(\d+), n=(\d+), n=(\d+)\)',title)
 return [int(v) for v in m.groups()] if m else ndefault
# Primary MSC and target symptoms, post-dose 180-300 min.
series=[]
for oi in [0,1,2,3]:
 o=outs[oi]; symptom=o['title'].replace('Mean ','').replace(' Score by Post-Treatment Evaluation Time Point','').replace(' Scores by Post-Treatment Evaluation Time Point','')
 for c in o['classes']:
  t=parse_minutes(c['title'])
  if not 180<=t<=300: continue
  ns=parse_ns(c['title'],[85,85,85]); m={q['groupId']:q for q in c['categories'][0]['measurements']}
  for gid,n,gname in zip(['OG000','OG001','OG002'],ns,[g['title'] for g in o['groups']]):
   series.append(dict(outcome_index=oi,symptom=symptom,time_min=t,group_id=gid,group=gname,n=n,mean=float(m[gid]['value']),sd=float(m[gid]['spread'])))
s=pd.DataFrame(series); s.to_csv(f'{OUT}/NCT01469234_postdose_180_300_series.tsv',sep='\t',index=False)
# Trapezoid AUC. Because repeated-time covariance is unavailable, report a Cauchy-Schwarz worst-case SE
# (all time-point errors perfectly correlated) for a conservative inferential bound.
auc=[]
for (sym,g),d in s.groupby(['symptom','group']):
 d=d.sort_values('time_min'); t=d.time_min.to_numpy(); y=d['mean'].to_numpy(); v=(d.sd.to_numpy()**2)/d.n.to_numpy()
 w=np.zeros(len(t)); w[0]=(t[1]-t[0])/2; w[-1]=(t[-1]-t[-2])/2; w[1:-1]=(t[2:]-t[:-2])/2
 auc.append(dict(symptom=sym,group=g,auc=float((w*y).sum()),auc_se_independent=float(np.sqrt((w**2*v).sum())),auc_se_worst_case=float((w*np.sqrt(v)).sum()),n_timepoints=len(t)))
auc=pd.DataFrame(auc)
contr=[]
for sym in auc.symptom.unique():
 p=auc[(auc.symptom==sym)&(auc.group=='Placebo')].iloc[0]
 for g in ['Fexofenadine','Loratadine']:
  a=auc[(auc.symptom==sym)&(auc.group==g)].iloc[0]; eff=a.auc-p.auc; se=np.sqrt(a.auc_se_worst_case**2+p.auc_se_worst_case**2)
  contr.append(dict(symptom=sym,active=g,auc_active=a.auc,auc_placebo=p.auc,effect_active_minus_placebo=eff,se=se,ci_low=eff-z*se,ci_high=eff+z*se,p_two_sided=2*norm.sf(abs(eff/se))))
contr=pd.DataFrame(contr); contr['fdr_bh']=multipletests(contr.p_two_sided,method='fdr_bh')[1]
contr.to_csv(f'{OUT}/NCT01469234_AUC_180_300_contrasts.tsv',sep='\t',index=False)
print('\nNCT01469234 POST-DOSE AUC 180-300 (negative favors active; worst-case covariance bound)')
print(contr.to_string(index=False))
# 300-minute endpoint contrasts for target symptoms.
end=[]
for sym in ['Major Symptom Complex (MSC) (From 180 Minutes to 300 Minutes)','Individual Symptom Score for Runny Nose by Post-Treatment Evaluation Time Point','Individual Symptom Score for Itchy Nose by Post-Treatment Evaluation Time Point','Individual Symptom Scores for Sneezing by Post-Treatment Evaluation Time Point']:
 d=s[(s.symptom==sym)&(s.time_min==300)].set_index('group')
 p=d.loc['Placebo']
 for g in ['Fexofenadine','Loratadine']:
  a=d.loc[g]; se=np.sqrt(a.sd**2/a.n+p.sd**2/p.n); eff=a['mean']-p['mean']
  end.append(dict(symptom=sym,active=g,mean_active=a['mean'],mean_placebo=p['mean'],effect_active_minus_placebo=eff,se=se,ci_low=eff-z*se,ci_high=eff+z*se,p_two_sided=2*norm.sf(abs(eff/se))))
end=pd.DataFrame(end); end['fdr_bh']=multipletests(end.p_two_sided,method='fdr_bh')[1]
end.to_csv(f'{OUT}/NCT01469234_300min_symptom_contrasts.tsv',sep='\t',index=False)
print('\nNCT01469234 300-MINUTE ENDPOINT')
print(end.to_string(index=False))
