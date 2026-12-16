import json,sys,os,time,requests
sys.path.insert(0,'/app/analysis');import netutil
rows=json.load(open(sys.argv[1]));outdir=sys.argv[2];mate=int(sys.argv[3]);os.makedirs(outdir,exist_ok=True)
for r in rows:
 u='https://'+r['fastq_ftp'].split(';')[mate];o=os.path.join(outdir,os.path.basename(u))
 if os.path.exists(o):continue
 for a in range(8):
  try:
   with requests.get(u,stream=True,timeout=(30,180)) as z:
    z.raise_for_status();open(o,'wb').write(z.content);print(o,os.path.getsize(o),flush=True);break
  except Exception as e:print('retry',a,e,flush=True);time.sleep(2*(a+1))
