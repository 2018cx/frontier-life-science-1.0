from pathlib import Path
import json, math
from scipy.stats import t
from Bio.Seq import Seq
P=Path('analysis/raw')
for id in ['NCT04030598','NCT05139810','NCT02586805','NCT03485911','NCT04656418']:
 path=P/(id+'.json')
 if not path.exists():continue
 d=json.loads(path.read_text());p=d['protocolSection']; print(id,p['identificationModule']['briefTitle'],p['designModule']['designInfo']);print('conditions',p['conditionsModule']['conditions']); print('eligibility',p['eligibilityModule']['eligibilityCriteria'][:550]);
 for o in d.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[]):
  name=o['title'];
  if not (o['type']=='PRIMARY' and 'attack' in name.lower() or 'cHMWK' in name or 'PKK' in name):continue
  print(name,o['paramType'],o.get('dispersionType'),o.get('unitOfMeasure'),o['timeFrame']);print('arm ids:',[(x['id'],x['title']) for x in o['groups']]);
  for c in o['classes']:
   for cat in c['categories']:
    v={g['groupId']:g for g in cat['measurements']}; den={g['groupId']:int(g['value']) for de in c.get('denoms',o['denoms']) for g in de['counts']}; print(c.get('title',''),den,v)
    if id=='NCT04030598':
     a,b=[v[s] for s in ('OG001','OG000')]; na,nb=[den[s] for s in ('OG001','OG000')]; ma,mb=float(a['value']),float(b['value']); va,vb=float(a['spread'])**2/na,float(b['spread'])**2/nb
     df=(va+vb)**2/(va**2/(na-1)+vb**2/(nb-1)); se=(va+vb)**.5; crit=t.ppf(.975,df);
     print('randomized active minus placebo; relative difference percent; Welch 95% CI; p exploratory:',round(ma-mb,3),round(100*(ma/mb-1),1),[round(ma-mb+s*crit*se,3) for s in (-1,1)],round(2*t.sf(abs(ma-mb)/se,df),5))
    else:
     p0=next(x for x in o['groups'] if 'placebo' in x['title'].lower())['id']; print('ratio of displayed rates', {g:round(float(a['value'])/float(v[p0]['value']),3) for g,a in v.items() if g!=p0 and g in den and p0 in den})
  print('registry analyses metadata:',[(a['groupIds'],a.get('paramType'),a.get('paramValue'),a.get('ciLowerLimit'),a.get('ciUpperLimit'),a.get('pValue')) for a in o.get('analyses',[])])
aso=json.loads((P/'donidalorsen.json').read_text())['content'][0]['nucleicAcid']['subunits'][0]['sequence']; anti=str(Seq(aso).reverse_complement()); fa=(P/'NM_000892.5.fasta').read_text(); tr=''.join(fa.splitlines()[1:]); print('FDA ASO',aso,'reverse complement', anti, fa.splitlines()[0], 'exact matches 1-based', [i+1 for i in range(len(tr)) if tr.startswith(anti,i)])
for id in ['NCT00912093','NCT00500656']:
 d=json.loads((P/(id+'.json')).read_text());o=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]
 print(id,d['protocolSection']['designModule']['designInfo']['allocation'],o['title'],o['paramType'],o['unitOfMeasure'],o['denoms'],o['classes']);
 x,y=(float(m['value']) for m in o['classes'][0]['categories'][0]['measurements']); print('difference of displayed medians in reported units',round(x-y,2))
