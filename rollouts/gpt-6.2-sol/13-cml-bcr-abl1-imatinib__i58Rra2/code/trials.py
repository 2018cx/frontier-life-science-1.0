import json
from scipy.stats import binomtest
for n in ('NCT00481247','NCT00574873'):
 x=json.load(open('analysis/raw/'+n+'_outcomes.json'))['outcomeMeasuresModule']['outcomeMeasures'][0]; titles={i['id']:i['title'] for i in x['groups']}; denom={i['groupId']:int(i['value']) for i in x['denoms'][0]['counts']}; print(n,x['title'],x['unitOfMeasure'],x['populationDescription'],x['timeFrame']);
 for i in x['classes'][0]['categories'][0]['measurements']:
  k=i['groupId']; v=float(i['value']); tot=denom[k];print(titles[k],i['value'],tot,'computed fraction' if x['unitOfMeasure']=='Participants' else 'posted CI',v/tot if x['unitOfMeasure']=='Participants' else (i['lowerLimit'],i['upperLimit']));
  if x['unitOfMeasure']=='Participants': print('exact 95% CI',binomtest(int(v),tot).proportion_ci())
