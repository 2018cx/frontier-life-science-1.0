import sys,json,requests,time
sys.path.insert(0,'/app/analysis');import net;net.install()
T=json.load(open('/app/analysis/data/pubchem_assaysummary.json'))['Table'];C=T['Columns']['Column'];rows=[dict(zip(C,r['Cell'])) for r in T['Row']]
aids=sorted({int(r['AID']) for r in rows if 'braf' in (r['Assay Name']+' '+r['Target GeneID']).lower()})
for aid in aids:
 try:
  r=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/description/JSON',timeout=20)
  a=r.json()['PC_AssayContainer'][0]['assay']; src=a.get('descr',{}).get('aid_source',{}); name=a.get('descr',{}).get('name','')
  print(aid,src.get('db',{}).get('name'),src.get('db',{}).get('source_id'),name[:150],sep='\t')
 except Exception as e:print(aid,'ERR',e,sep='\t')
