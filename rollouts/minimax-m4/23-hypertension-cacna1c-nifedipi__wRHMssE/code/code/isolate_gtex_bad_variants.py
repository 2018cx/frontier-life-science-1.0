#!/usr/bin/env python3
import json,subprocess,sys,time,pathlib
url='https://gtexportal.org/api/v2/association/dyneqtl?datasetId=gtex_v8'
def req(body,label):
 p=pathlib.Path('/tmp')/(label+'.json'); json.dump(body,open(p,'w'))
 for a in range(3):
  subprocess.run(['/app/analysis/code/curl_doh.sh','--max-time','60',url,'-H','Content-Type: application/json','--data-binary',f'@{p}','-o','/tmp/out.json'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  try:
   x=json.load(open('/tmp/out.json'))
   if 'data' in x: return x
  except: pass
  time.sleep(1)
 return None
def split(body,label):
 x=req(body,label)
 if x is not None: return [], [d['variantId'] for d in x['data']]
 if len(body)==1: return [body[0]['variantId']],[]
 m=len(body)//2; a,ad=split(body[:m],label+'L'); b,bd=split(body[m:],label+'R'); return a+b,ad+bd
body=json.load(open(sys.argv[1])); bad,good=split(body,'iso'); print('bad',bad); print('good',len(good)); json.dump(bad,open(sys.argv[2],'w'))
