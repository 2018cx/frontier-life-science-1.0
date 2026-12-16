"""Extract registered group measurements and re-express controlled comparisons.
For INO102141 read numerical table rows only, not the sponsor's conclusions.
"""
import json,re,csv
from pathlib import Path
import pandas as pd
from pypdf import PdfReader
P=Path('/app/data/raw'); T=Path('/app/analysis/tables')
read=lambda f:json.loads((P/f).read_text())
chem=[('cid2.txt','20469.aids.json'),('cid.txt','21700.aids.json'),('cid3.txt','62965.aids.json'),('21mp','beclo21aids')]
nos=set(read('assay.txt')['IdentifierList']['AID']); print('Human NOS2 gene ID 4843: indexed assays',len(nos))
for identity,assays in chem:
 a=read(identity)['PropertyTable']['Properties'][0]; j=read(assays)
 ids=set(j['InformationList']['Information'][0]['AID']) if 'InformationList' in j else set(); print(a['Title'],a['CID'],a['InChIKey'],len(ids),sorted(ids&nos))
 if not ids: print('index response:',j.get('Fault'))
for file in ['tox_control']:
 with (P/file).open() as h: rows=list(csv.DictReader(h))
 for row in rows:
  if row['PUBCHEM_CID'] in ('20469','21700','5743','5794'):
   print('Tox21 GR',row['PUBCHEM_CID'],row['PUBCHEM_ACTIVITY_OUTCOME'],row['AC50'],row['HITC'])
with (P/'GR450full').open() as h:
 for row in csv.DictReader(h):
  if row['PUBCHEM_CID']=='20469':print('GR-GFP translocation concentration series',[(k,v) for k,v in row.items() if k.startswith('Activity at') and v])

pdf=PdfReader(P/'INO102141.pdf'); no=pdf.pages[10].extract_text(extraction_mode='layout'); lar=pdf.pages[8].extract_text(extraction_mode='layout'); x=[]
for line in no.splitlines():
 if m:=re.match(r'^\s*(7|10|14)\s+GW274150 90mg vs Placebo\s+([\d.]+)\s+([\d.]+),\s+([\d.]+)\s*$',line):
  day,val,lo,hi=map(float,m.groups()); x.append(dict(endpoint='trough exhaled NO',contrast='GW274150 vs placebo; percent change from placebo ratio',day=day,effect=100*(val-1),lo=100*(lo-1),hi=100*(hi-1)))
num=r'(-?\d+\.\d+)'; i=0
for method in ('GW274150','Singulair'):
 for m in re.finditer(r'(?m)^([^\n]*?)'+method+r'\s+\d+mg\s+'+r'\s+'.join([num]*4)+r',\s+'+num,lar):
  prefix,a,b,delta,lo,hi=m.groups(); x.append(dict(endpoint=('minimum late FEV1' if i%2==0 else 'weighted mean late FEV1'),contrast=method+' vs placebo, liters',day=14,effect=float(delta),lo=float(lo),hi=float(hi))); i+=1
assert len(x)==7, x
out=pd.DataFrame(x);out.to_csv(T/'INO102141_reanalysis.tsv',sep='\t',index=False);print(out.to_string(index=False))
j=read('NCT00394329.data'); outcomes=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']; o=next(o for o in outcomes if 'exhaled nitric oxide' in o['title'].lower()); exacerb=next(o for o in outcomes if o['type']=='PRIMARY'); totals={x['groupId']:int(x['value']) for x in o['denoms'][0]['counts']}; groups={x['id']:x['title'] for x in o['groups']}; print('TREXA outcome scale as registered:',o['unitOfMeasure']); d={x['groupId']:x for x in o['classes'][0]['categories'][0]['measurements']}; e={x['groupId']:x for x in exacerb['classes'][0]['categories'][0]['measurements']};
re=[]
for g,n in totals.items():
 re.append({'arm':groups[g],'n':n,'eNO_estimate':float(d[g]['value']),'eNO_SE':float(d[g]['spread']),'eNO_change_difference_vs_placebo':float(d[g]['value'])-float(d['OG003']['value']),'systemic_steroid_exacerbations':int(e[g]['value'])})
t=pd.DataFrame(re);t.to_csv(T/'TREXA_extracted.tsv',sep='\t',index=False);print(t.to_string(index=False))
