import sys,os,json,threading,pysam;sys.path.insert(0,'/app/analysis');import net_tools;net_tools.arm()
from pysam_proxy import open_proxy
coords=json.load(open('/app/data/raw/ensembl_gene_coords.json'))
s=open_proxy();os.environ['http_proxy']=f'http://127.0.0.1:{s.server_port}';os.environ['HTTP_PROXY']=os.environ['http_proxy']
files={
'urate':('http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90319001-GCST90320000/GCST90319906/harmonised/GCST90319906.h.tsv.gz','/app/data/raw/GCST90319906.h.tsv.gz.tbi'),
'gout':('http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90399001-GCST90400000/GCST90399701/harmonised/GCST90399701.h.tsv.gz','/app/data/raw/GCST90399701.h.tsv.gz.tbi')}
tabs={k:pysam.TabixFile(v[0],index=v[1]) for k,v in files.items()}
try:
 for c in coords:
  if c['symbol']=='IL1RN':continue
  a=max(1,c['start']-100000);b=c['end']+100000;reg=f"{c['chr']}:{a}-{b}"
  for k,t in tabs.items():
   lines=list(t.fetch(region=reg));open(f"/app/data/raw/{'u' if k=='urate' else 'g'}_{c['symbol']}_locus.tsv",'w').write('\n'.join(lines)+'\n');print(k,c['symbol'],len(lines),flush=True)
finally:
 for t in tabs.values():t.close()
 s.shutdown()
