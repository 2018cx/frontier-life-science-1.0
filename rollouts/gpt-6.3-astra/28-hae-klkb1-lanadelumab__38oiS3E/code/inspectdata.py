import json,glob,importlib.util
for m in ['Bio','numpy','scipy','gemmi','freesasa']:print(m,importlib.util.find_spec(m)!=None)
for k in glob.glob('0*'):
 j=json.load(open(k));print(k,j['protocolSection']['identificationModule']['briefTitle']);
 for i,x in enumerate(j.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])):
  if not i or any(y in x['title'].lower() for y in ['kallik','kinin','attack-free','attack free','prekall']):print(i,x['title'][:120])
for k in ['KLKB1','KNG1','F12','SERPING1']:
 j=json.load(open(k));print(k,[(x['type'],x['location']['start'].get('value'),x['description']) for x in j['features'] if x['type'] in ['Site','Active site','Peptide','Chain','Domain','Binding site']][:25]);
 if k=='KLKB1':print([x['id'] for x in j['uniProtKBCrossReferences'] if x['database']=='PDB'])
print([x.strip() for x in open('4OGY') if x.startswith(('SEQRES   1 ','REMARK   2 RESOLUTION','EXPDTA','REMARK   3   FREE R VALUE '))][:18]);print([x[:420] for x in open('thera') if 'Lanadelumab' in x])
