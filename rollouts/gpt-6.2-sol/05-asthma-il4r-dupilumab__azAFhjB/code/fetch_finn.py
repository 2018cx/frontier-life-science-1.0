from concurrent.futures import ThreadPoolExecutor
import requests,pysam,pathlib,gzip
p=pathlib.Path('/app/data/raw'); b='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_'

def fetch(tag):
 u=b+tag+'.gz'; r=requests.get(u+'.tbi',timeout=25); r.raise_for_status(); idx=p/(tag+'.tbi');idx.write_bytes(r.content)
 with pysam.TabixFile(u,index=str(idx)) as f, gzip.open(p/(tag+'.locus.tsv.gz'),'wt') as o:
  for line in f.header:o.write(line+'\n')
  print(tag,'header',f.header,'contigs',f.contigs[:18],flush=True)
  n=0
  for line in f.fetch('16',26313461,28365558): n+=1;o.write(line+'\n')
  print(tag,n,flush=True)
with ThreadPoolExecutor(4) as t:list(t.map(fetch,['J10_ASTHMA_MAIN_EXMORE','ASTHMA_ALLERG','ASTHMA_NAS','ASTHMA_CHILD_EXMORE']))
