import json,re,collections,subprocess
j=json.load(open('/app/analysis/omeprazole_assaysummary.json'))['Table']; cols=j['Columns']['Column']; aids={}
for vals in j['Row']:
 d=dict(zip(cols,vals['Cell']))
 if d['Target GeneID']=='495' or d['Target Accession']=='P20648' or re.search(r'H.?/K.?ATPase|proton pump',d.get('Assay Name',''),re.I):
  aids[str(d['AID'])]=d['Assay Name']
out=[]
for aid,name in sorted(aids.items(),key=lambda x:int(x[0])):
 u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/description/JSON'
 p=subprocess.run(['curl','-sS','--max-time','20','--resolve','pubchem.ncbi.nlm.nih.gov:443:130.14.29.110',u],capture_output=True)
 a=json.loads(p.stdout)['PC_AssayContainer'][0]['assay']['descr']
 out.append({'aid':int(aid),'source':a.get('aid_source',{}).get('db',{}).get('name'),'assay_name':a.get('name')})
json.dump(out,open('/app/analysis/omeprazole_direct_assay_sources.json','w'),indent=2)
print(json.dumps(out,indent=2));print(collections.Counter(x['source'] for x in out))
