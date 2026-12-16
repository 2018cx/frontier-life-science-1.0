import sys,os,requests,gzip,concurrent.futures
sys.path.insert(0,os.path.dirname(__file__));import dns_resolve
dns_resolve._cache['storage.googleapis.com']='64.233.189.207'
base='https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/tpms-by-tissue/gene_tpm_2017-06-05_v8_{}.gct.gz'
tissues=['artery_aorta','artery_coronary','artery_tibial','heart_left_ventricle','heart_atrial_appendage']
def fetch(t):
 u=base.format(t);r=requests.get(u,stream=True,timeout=(20,60));r.raise_for_status();gz=gzip.GzipFile(fileobj=r.raw)
 header=[]; rows={}
 for i,l in enumerate(gz):
  s=l.decode().rstrip()
  if i<3:header.append(s);continue
  p=s.split('\t');gid=p[1].split('.')[0]
  if p[2] in ['CACNA1C','CACNA1D']:
   rows[p[2]]=[p[1]]+p[3:]
  if len(rows)==2:break
 r.close();open(f'/app/analysis/data/tpm_rows_{t}.tsv','w').write('\n'.join(header+['\t'.join(v) for v in rows.values()])+'\n')
 print(t,[(k,len(v)) for k,v in rows.items()],flush=True)
 return t
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:list(ex.map(fetch,tissues))
