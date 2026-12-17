import pandas as pd,json
from scipy.stats import fisher_exact,mannwhitneyu
c=pd.read_csv('analysis/data/cells.gz',sep='\t');
print('stage summaries:')
for s in ['diagnosis','pre_blast_crisis','blast_crisis','blast_crisis_1_month_TKI']:
 x=c[c.Stage_1.eq(s)]; pos=(x.BCR_ABL_status=='positive').sum(); print(s,'positive',pos,'total',len(x),'fraction',pos/len(x))
print('\npaired patient counts diagnosis/remission')
for p in ['CML15','CML22','CML25','CML655','CML656','CML940']:
 x=c[c.Patient_id.eq(p)]
 d=x[x.Stage_1.eq('diagnosis')]; r=x[x.Stage_1.str.contains('TKI')]
 if len(d) and len(r):print(p,'diagnosis',int((d.BCR_ABL_status=='positive').sum()),len(d),'TKI',int((r.BCR_ABL_status=='positive').sum()),len(r),'stages',r.Stage_1.value_counts().to_dict())
# clinical trial 00481247: primary and molecular outcomes
j=json.load(open('analysis/data/NCT00481247.json')); print('\ntrial',j['protocolSection']['identificationModule']['officialTitle'],'enrollment',j['protocolSection']['designModule']['enrollmentInfo'])
for x in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
 if x['title'].startswith('Number of Participants With Best Confirmed Complete Cytogenetic') or x['title'].startswith('Percentage of Participants With Major Molecular Response'):
  print(x['title'], 'desc=',x.get('description'),'groups=',[(g['title'],g.get('description')) for g in x.get('groups',[])], 'denom=',x.get('denoms'),'classes=',x.get('classes'))
# phase II patients with imatinib arms
j=json.load(open('analysis/data/NCT00070499.json')); print('\ntrial',j['protocolSection']['identificationModule']['officialTitle'],'enrollment',j['protocolSection']['designModule']['enrollmentInfo'])
for x in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
 if x['title'].startswith('Molecular Response Rate at 12 Months'):
  print(x['title'],'desc=',x.get('description'),'groups=',[g['title'] for g in x.get('groups',[])], 'denom=',x.get('denoms'),'classes=',x.get('classes'))
