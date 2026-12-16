#!/usr/bin/env python3
import json,requests,sys,os
for acc in sys.argv[1:]:
 j=json.load(open(f'/app/analysis/tables/{acc}_series.json'))
 print('\n',acc)
 for u in j['series'].get('supplementary_file',[]):
  u=u.replace('ftp://','https://')
  try:
   r=requests.head(u,timeout=60,allow_redirects=True)
   print(r.status_code,r.headers.get('content-length'),u)
  except Exception as e: print('ERR',e,u)
