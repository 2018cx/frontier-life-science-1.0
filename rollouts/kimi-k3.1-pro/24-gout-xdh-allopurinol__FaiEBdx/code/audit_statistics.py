import json,csv,pandas as pd,numpy as np,zipfile,hashlib,os
print('DISEASE-TARGET LOCAL GENETIC ASSOCIATION')
for x in json.load(open('/app/analysis/tables/urate_lead_v4.json')):print(x)
print('variant 84 P_adj',json.load(open('/app/analysis/tables/urate_lead_v4.json'))[0]['p_gc']*84)
r=list(csv.DictReader(open('/app/analysis/tables/gout_GCST90077877_XDH.tsv'),delimiter='\t'))
r=sorted(r,key=lambda r:float(r['p_value']))
print('UKB gout XDH ±500kb rows',len(r),'min',r[0],'common EAF>1%',sum(float(x['effect_allele_frequency'])>.01 for x in r),'P<5e-8',sum(float(x['p_value'])<5e-8 for x in r))
print('\nCRYSTAL PERTURBATION STRAINS')
s=pd.read_csv('/app/analysis/tables/GSE312908_all_strain_summary.csv')
for strain in ['C57','BalB','NOD','DBA']:
 for gene in ['Xdh','Il1b','Cxcl2','Nlrp3']:
  d=s[(s.strain==strain)&(s.gene==gene)].set_index('treatment')
  print(strain,gene,'n',d.loc['PBS','n'],d.loc['MSUc5h','n'],'median TPM PBS',d.loc['PBS','TPM_median'],'2h',d.loc['MSUc2h','TPM_median'],'5h',d.loc['MSUc5h','TPM_median'],'5h/PBS',d.loc['MSUc5h','TPM_median']/d.loc['PBS','TPM_median'])
print('\nSTRUCTURE')
print('3BDJ Mo distances',[i['N8_Mo_angstrom'] for i in json.load(open('/app/analysis/tables/oxypurinol_structure_analysis.json'))['structure']])
print('8J79 Mo distances',json.load(open('/app/analysis/tables/8J79_ligand_moco_distances.json')))
print('Sequence map',{x['chain'] if False else '3jd':None})
print('Human eq seq high score etc above.')
print('\nTRIALS SELECTED')
for r in json.load(open('/app/analysis/tables/clinical_effects.json')): print(r)
D=json.load(open('/app/data/raw/ctg_NCT00819585.json'))
o=D['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][2]
short=[]
for cl in o['classes']:
 for cat in cl['categories']:
  obj={'time':cl['title']}
  for m in cat['measurements']:
   if m['groupId'] in ['OG000','OG004','OG006']:obj[m['groupId']]=m['value']
  short.append(obj)
print('EARLY AND LATE FLARES',short)
json.dump(short,open('/app/analysis/tables/NCT00819585_flare_times.json','w'),indent=2)
