import requests,json,pathlib
s=requests.Session()
for aid in ['1904','651810','651811','743121','743454','1053208','1117281','1117357','1159506','1159578','1224826','1224828','1224830','1508588','729255']:
 r=s.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/assay/'+aid+'/JSON',timeout=90)
 if r.ok:
  pathlib.Path('/app/data/pubchem_assay_'+aid+'.json').write_bytes(r.content)
  d=r.json()['record']
  print('\n###',aid)
  print('name',d['record_title'])
  for sec in d.get('sections',[]):
   if sec['toc_heading'] in ['Description','Target','BioAssay Annotations']:
    print(sec['toc_heading'],json.dumps(sec)[:5000])
 print(aid,r.status_code,len(r.content),flush=True)
for name,pattern in [('lanadelumab','INN')]:
 for method in ['GET','POST']:
  for suffix in [('query.php?mabtype='+name),('details?')]:pass
 for endpoint in ['https://www.imgt.org/mAb-DB/search?name=lanadelumab','https://www.imgt.org/mAb-DB/search?query=lanadelumab','https://www.imgt.org/mAb-DB/search.php?name=lanadelumab','https://www.imgt.org/mAb-DB/mab?in_name=lanadelumab']:
  try:
   r=s.get(endpoint,timeout=60)
   print('IMGT',r.status_code,len(r.content),r.url)
   if 'lanadelumab' in r.text.lower():
    print(r.text[-5000:]);break
  except Exception as e:print(e)
