import json
for p in ['/app/data/raw/aid2116512.json','/app/data/raw/aid1774096.json']:
 d=json.load(open(p))['PC_AssaySubmit']['assay']['descr']
 print('\n',p)
 print('name:',d['name'])
 print('source:',d['aid_source'])
 print('xrefs:',d.get('xref'))
 print('results:',d.get('results'))
 print('comments:',d.get('comment'))
