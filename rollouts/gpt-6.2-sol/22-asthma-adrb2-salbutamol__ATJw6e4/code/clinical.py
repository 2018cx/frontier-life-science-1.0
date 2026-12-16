import csv,json,math
from pathlib import Path
from scipy.stats import t
from rdkit import Chem
from rdkit.Chem import Descriptors
p=Path('data/raw'); tab=[]
def db(n):return json.load((p/(n+'.json')).open())
def outcomes(n):return db(n)['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
def extract(n,o):
 m={v['id']:v['title'] for v in o['groups']}; ds={v['groupId']:v['value'] for d in o.get('denoms',[]) for v in d['counts']}; print(n,o['title'],o.get('unitOfMeasure'),o.get('paramType'),o.get('dispersionType'))
 rows=[]
 for c in o['classes']:
  for a in c['categories']:
   for v in a['measurements']:
    row=[m[v['groupId']],c.get('title'),a.get('title'),ds.get(v['groupId']),v.get('value'),v.get('spread'),v.get('lowerLimit'),v.get('upperLimit')]; rows.append(row);tab.append([n,o['title'],o.get('unitOfMeasure'),*row]); print(row)
 for a in o.get('analyses',[]):print('registry comparison',[(m[z]) for z in a['groupIds']],[(k,a.get(k)) for k in ['paramValue','ciPctValue','ciLowerLimit','ciUpperLimit','pValue','statisticalMethod']]);
 return rows
n='NCT01791972'; x=extract(n,outcomes(n)[0]); a,b=[float(y[4]) for y in x];print('calculated percent point difference active - placebo',round(a-b,2),'fractional reduction',round((b-a)/b,3))
n='NCT02584257';x=extract(n,outcomes(n)[0]); a=[float(y[4]) for y in x]; print('calculated active - placebo registered log units',[round(q-a[0],3) for q in a[1:]]);print('log base notes',outcomes(n)[0].get('description'))
n='NCT06644924';
for o in outcomes(n):
 if 'Placebo - Superiority' in o['title']:
  x=extract(n,o); print('difference first minus second',float(x[0][4])-float(x[1][4]));
print('active and placebo masking',db(n)['protocolSection']['designModule']['designInfo']['maskingInfo']['maskingDescription'].split('\n\n')[0]);print('trial baseline requirements',db(n)['protocolSection']['eligibilityModule']['eligibilityCriteria'][:3400]);
n='NCT05555290'; extract(n,outcomes(n)[2]);print('postchallenge protocol',outcomes(n)[2]['description']);print(db(n)['protocolSection']['descriptionModule']['briefSummary'])
n='NCT00708227';x=extract(n,outcomes(n)[3]); print('post challenge genotype protocol',outcomes(n)[3]['description']);
for i in [0,2]:
 a,b=x[i:i+2]; na,nb=int(a[3]),int(b[3]); d=float(a[4])-float(b[4]); va,vb=float(a[5])**2/na,float(b[5])**2/nb; se=math.sqrt(va+vb); df=(va+vb)**2/(va**2/(na-1)+vb**2/(nb-1)); lim=t.ppf(.975,df)*se;print('exploratory Arg-Arg minus Gly-Gly',a[0],round(d,1),'95% Welch CI',round(d-lim,1),round(d+lim,1))
n='NCT01196377'; x=extract(n,outcomes(n)[0]);a,b=x[:4],x[4:];print('acute trial: group-level pre/post differences (percentage points of predicted FEV1)',[float(j[4])-float(i[4]) for i,j in zip(a,b)])
n='NCT01747629'; extract(n,outcomes(n)[1]);
mw=Descriptors.MolWt(Chem.SDMolSupplier(str(p/'sdf2'))[0]);
for n in ['NCT01747629','NCT06433908']:
 for o in outcomes(n):
  if o['title'].startswith('Maximum Observed Plasma') or 'Maximum Observed Plasma Concentration' in o['title']:
   x=extract(n,o); print('method',o.get('description')); unit=o['unitOfMeasure'];factor={'ng/mL':1000,'pg/mL':1,'Picogram per milliliter (pg/mL)':1,'nanograms per milliliter (ng/mL)':1000}.get(unit)
   if factor: print('total plasma Cmax nM',[(r[0],r[1],r[2],round(float(r[4])*factor/mw,3)) for r in x if r[4] and r[4]!='NA'])
with open('analysis/tables/clinical_endpoints.csv','w') as f:
 w=csv.writer(f);w.writerow(['registry','endpoint','unit','result_group','class','category','denominator','value','spread','lower','upper']);w.writerows(tab)
