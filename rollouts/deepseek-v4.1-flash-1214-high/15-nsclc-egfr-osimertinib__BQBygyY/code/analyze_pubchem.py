import json, requests
j=json.load(open('/app/analysis/raw/pubchem_assaysummary.json'))['Table']; cols=j['Columns']['Column']
rows={str(r['Cell'][cols.index('AID')]):dict(zip(cols,r['Cell'])) for r in j['Row']}
series={
 'recombinant_preincubated_30min':['1896772','1896773','1896774','1896775'],
 'recombinant_kinase_glo_40min':['1382532','1382533','1382534'],
 'cell_autophosphorylation_sandwich_ELISA':['1289545','1289555','1289550','1289551','1289546','1289554'],
 'cell_autophosphorylation_3h_ELISA':['1321095','1321093','1321094','1321092'],
}
out={'series':{}}
for name,aids in series.items():
 vals=[]
 for aid in aids:
  d=rows[aid]; vals.append({'aid':aid,'sid':d['SID'],'cid':d['CID'],'activity':float(d['Activity Value [uM]']),'name':d['Assay Name']})
 wt=next(x['activity'] for x in vals if 'wild' in x['name'].lower())
 for x in vals:x['WT_over_variant_IC50_ratio']=round(wt/x['activity'],3) if x['activity']>0 else None
 out['series'][name]={'wild_type_uM':wt,'measurements':vals}
# compound identity and raw structure
prop=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71496458/property/Title,MolecularFormula,CanonicalSMILES,InChIKey/JSON',timeout=30).json()
sdf=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71496458/SDF?record_type=2d',timeout=30).text
open('/app/analysis/raw/osimertinib_cid71496458.sdf','w').write(sdf)
out['compound']=prop
open('/app/analysis/pubchem_selectivity.json','w').write(json.dumps(out,indent=2))
for name,s in out['series'].items():
 print(name)
 for x in s['measurements']:
  print(' ',x['aid'],x['activity'],'ratio',x['WT_over_variant_IC50_ratio'],x['name'][:110])
print(out['compound'])
