from concurrent.futures import ThreadPoolExecutor
import pysam,pathlib,requests,time
p=pathlib.Path('/app/data/raw'); base='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/'
def run(arg):
 s,d=arg; u=f'{base}{s}/{d}/{d}.all.tsv.gz'; print(u,flush=True)
 try:
  ix=requests.get(u+'.tbi',timeout=20); print(d,'index',ix.status_code,len(ix.content),flush=True);ix.raise_for_status(); t=p/(d+'.tbi');t.write_bytes(ix.content)
  with pysam.TabixFile(u,index=str(t)) as f:
   lines=list(f.fetch('16',26313461,28365558)); print(d,'n',len(lines), 'example',lines[0], 'header',f.header,flush=True)
   import gzip
   with gzip.open(p/(d+'.locus.tsv.gz'),'wt') as g:
    for row in lines:g.write(row+'\n')
 except Exception as e: print(d,type(e),e,flush=True)
with ThreadPoolExecutor(2) as pool: list(pool.map(run,[('QTS000015','QTD000271'),('QTS000026','QTD000454')]))
