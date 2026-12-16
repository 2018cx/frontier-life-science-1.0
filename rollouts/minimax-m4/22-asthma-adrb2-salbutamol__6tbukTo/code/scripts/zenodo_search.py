#!/usr/bin/env python3
import sys,json
sys.path.insert(0,'analysis/scripts')
import net,requests
for term in sys.argv[1:]:
 r=requests.get('https://zenodo.org/api/records',params={'q':term,'size':25},timeout=120);r.raise_for_status();d=r.json()
 print('\nTERM',term,'hits',d['hits']['total'])
 for x in d['hits']['hits']:
  md=x['metadata']; print(x['id'],'|',md.get('title'),'|',md.get('resource_type',{}).get('type'),'|',md.get('publication_date'),'| files',len(x.get('files',[])))
