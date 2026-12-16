import json,re,numpy as np,pandas as pd
from scipy.stats import norm
from pathlib import Path
raw=Path('data/raw');rng=np.random.default_rng(123)
ks=['Liver','Muscle_Skeletal','Artery_Aorta','Artery_Coronary','Kidney_Cortex','Adipose_Subcutaneous','Heart_Left_Ventricle']
rows=[]
for g in ['ACLY','SLC27A2']:
 meds={x['tissueSiteDetailId']:x['median'] for x in json.load(open(raw/(g+'_gtmed')))['data']}
 samples={x['tissueSiteDetailId']:np.array(x['data']) for x in json.load(open(raw/(g+'_gtsamples')))['data']}
 for k in ks:
  v=samples[k];q=np.quantile(v,[.25,.5,.75]); rows.append((g,k,len(v),*q,meds[k],sum(v==0)))
 liver, muscle=samples['Liver'],samples['Muscle_Skeletal'];
 boot=[np.median(rng.choice(v,size=(4000,len(v)),replace=True),axis=1) for v in (liver,muscle)];
 print(g,'median liver/muscle',round(np.median(liver)/np.median(muscle),3),'bootstrap median difference (unpaired)',np.quantile(boot[0]-boot[1],[.025,.975]),'muscle zero median bootstraps',sum(boot[1]==0),'tissue median rank liver',1+sum(v>meds['Liver'] for v in meds.values()),'of',len(meds))
d=pd.DataFrame(rows,columns='gene tissue n q25 median q75 portal_median zeros'.split());d.to_csv('analysis/tables/expression.tsv',sep='\t',index=False);print(d.to_string(index=False))
for g,p in [('ACLY','hpaACLYt'),('SLC27A2','hpafat')]:
 text=(raw/p).read_text();match=re.search(r"\$\('#rnaThumb1'\)\.barChart\((\[.*?\]),\s*\{",text)
 if match is None:continue
 x=json.loads(match.group(1)); print('HPA tissue mass spectrometry',g,'detected in',sum(y['value'] is not None for y in x),'of',len(x));print([(y['label'],y['value'],y['tooltip']) for y in x if y['label'].lower() in ('liver','skeletal muscle','kidney','heart muscle','small intestine','aorta','adrenal gland')]);pd.DataFrame(x).to_csv('analysis/tables/'+g+'_HPA_MS.tsv',sep='\t',index=False)
for a in ['ACLY_eqtl','GT_sqtl_liv','GT_all_eqtl']:
 j=json.load(open(raw/a));print(a,j['paging_info'],[(t,min(x['pValue'] for x in j['data'] if x['tissueSiteDetailId']==t)) for t in sorted({x['tissueSiteDetailId'] for x in j['data']})])
j=json.load(open(raw/'trial'));o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0];print(j['protocolSection']['designModule']['designInfo']);print(o['title'],o['groups'],o['analyses']); ns=np.array([int(x['value']) for x in o['denoms'][0]['counts']]); events=np.array([int(x['value']) for x in o['classes'][0]['categories'][0]['measurements']]);
risks=events/ns; lr=np.log(risks[0]/risks[1]); se=np.sqrt(sum(1/events-1/ns));diff=risks[0]-risks[1]; se2=np.sqrt(sum(risks*(1-risks)/ns));print('n/ev',ns,events,'risks',risks,'unadjusted RR (95% CI)',np.exp(lr),np.exp(lr+np.array([-1,1])*1.96*se),'RD CI',diff,diff+np.array([-1,1])*1.96*se2)
