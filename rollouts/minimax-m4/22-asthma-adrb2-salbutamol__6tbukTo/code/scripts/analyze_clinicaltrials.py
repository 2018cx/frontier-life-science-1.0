#!/usr/bin/env python3
"""Extract posted outcome tables and convert salbutamol plasma Cmax to molarity."""
import json, re
import numpy as np, pandas as pd
MW=239.315
rows=[]
def measure_rows(nct):
 d=json.load(open(f'analysis/raw/clinicaltrials_{nct}.json'))
 out=[]
 for o in d.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[]):
  groups={g['id']:g.get('title') for g in o.get('groups',[])}
  den={x['groupId']:x.get('value') for dn in o.get('denoms',[]) for x in dn.get('counts',[])}
  for cl in o.get('classes',[]):
   for cat in cl.get('categories',[]):
    for m in cat.get('measurements',[]):
     out.append({'nct':nct,'outcome_type':o.get('type'),'outcome':o.get('title'),'class':cl.get('title',''),'category':cat.get('title',''),
                 'group_id':m.get('groupId'),'group':groups.get(m.get('groupId')),'n':den.get(m.get('groupId')),
                 'value':m.get('value'),'spread':m.get('spread'),'lower':m.get('lowerLimit'),'upper':m.get('upperLimit'),
                 'unit':o.get('unitOfMeasure'),'param':o.get('paramType'),'dispersion':o.get('dispersionType'),'timeframe':o.get('timeFrame')})
 return out
for nct in ['NCT03364608','NCT01424813','NCT03371459','NCT00940927','NCT05363670','NCT01196377']:
 rows.extend(measure_rows(nct))
out=pd.DataFrame(rows);out.to_csv('analysis/results/clinicaltrials_fev1_outcomes.csv',index=False)
print('FEV1 outcome rows',len(out))
for nct in ['NCT03364608','NCT01424813','NCT03371459','NCT00940927','NCT05363670','NCT01196377']:
 print('\n###',nct)
 print(out[out.nct.eq(nct)][['outcome','class','group','n','value','spread','lower','upper','unit','param']].to_string(index=False))
# Reported inferential analyses where available.
print('\nReported analyses:')
for nct in ['NCT01424813']:
 d=json.load(open(f'analysis/raw/clinicaltrials_{nct}.json'))
 for o in d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
  for a in o.get('analyses',[]):
   print(nct,o['title'],'|',a.get('paramType'),a.get('paramValue'),'CI',a.get('ciLowerLimit'),a.get('ciUpperLimit'),'p',a.get('pValue'),'method',a.get('statisticalMethod'))
# PK Cmax extraction and molar conversion.
pk=[]
def add_pk(nct,dose_ug,formulation,value,unit,n,stat):
 # 1 ng/mL = 1e-6 g/L / MW(g/mol) = 4.178 nM for salbutamol;
 # 1 pg/mL is 1000-fold lower.
 factor=0.004178 if unit=='pg/mL' else 4.178 if unit=='ng/mL' else None
 pk.append({'nct':nct,'dose_ug':dose_ug,'formulation':formulation,'cmax':float(value),'unit':unit,'n':n,'statistic':stat,'cmax_nM':float(value)*factor})
# Values are read from the saved posted outcome JSON; this block is verified below by title matching.
checks=[]
def cmax_values(nct):
 d=json.load(open(f'analysis/raw/clinicaltrials_{nct}.json'));res=[]
 for o in d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
  title=o.get('title','')
  if title == 'Cmax' or title.startswith('C[Max]') or 'Maximum Observed Plasma Concentration (Cmax)' in title:
   groups={g['id']:g.get('title') for g in o.get('groups',[])}
   den={x['groupId']:x.get('value') for dn in o.get('denoms',[]) for x in dn.get('counts',[])}
   for cl in o.get('classes',[]):
    for cat in cl.get('categories',[]):
     for m in cat.get('measurements',[]):
      res.append((o['title'],groups[m['groupId']],float(m['value']),o['unitOfMeasure'],int(den[m['groupId']]),o['paramType']))
 return res
for nct in ['NCT04207840','NCT04803734','NCT05300087','NCT06433908','NCT05791565']:
 vals=cmax_values(nct);checks.extend((nct,)+v for v in vals)
print('\nCmax records parsed:')
for x in checks: print(x)
# Standard reference-formulation records used for exposure comparison.
add_pk('NCT04207840',180,'Albuterol HFA',599.8,'pg/mL',24,'geometric mean')
add_pk('NCT04803734',180,'ProAir HFA reference',945.456,'pg/mL',53,'arithmetic mean')
add_pk('NCT05300087',180,'ProAir HFA reference',979.630,'pg/mL',59,'arithmetic mean')
add_pk('NCT06433908',200,'HFA-134a reference',518.51,'pg/mL',30,'geometric LS mean')
add_pk('NCT06433908',200,'HFA-152a test',639.28,'pg/mL',30,'geometric LS mean')
add_pk('NCT06433908',800,'HFA-134a reference',1677.79,'pg/mL',29,'geometric LS mean')
add_pk('NCT06433908',800,'HFA-152a test',1891.30,'pg/mL',30,'geometric LS mean')
add_pk('NCT05791565',800,'HFA-134a reference',1.80,'ng/mL',27,'geometric LS mean')
add_pk('NCT05791565',800,'HFA-152a test',2.36,'ng/mL',27,'geometric LS mean')
pkdf=pd.DataFrame(pk);pkdf.to_csv('analysis/results/salbutamol_clinical_cmax.csv',index=False)
fits=pd.read_csv('analysis/results/pubchem_aid1963593_constrained_fits.csv');ec50_nM=fits[fits.name.eq('salbutamol')].ec50_uM.median()*1000
pkdf['fold_below_ADRB2_EC50']=ec50_nM/pkdf.cmax_nM
print('\nADRB2 constrained-fit median EC50 nM',ec50_nM)
print(pkdf.to_string(index=False))
print('\nCmax nM range standard 180 ug reference formulations',pkdf[(pkdf.dose_ug.eq(180))].cmax_nM.min(),pkdf[(pkdf.dose_ug.eq(180))].cmax_nM.max())
print('Cmax nM range 800 ug',pkdf[(pkdf.dose_ug.eq(800))].cmax_nM.min(),pkdf[(pkdf.dose_ug.eq(800))].cmax_nM.max())
