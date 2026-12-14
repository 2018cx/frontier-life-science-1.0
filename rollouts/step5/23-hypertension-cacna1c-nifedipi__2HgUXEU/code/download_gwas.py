import concurrent.futures, pathlib, subprocess, hashlib
root=pathlib.Path('/app/data/gwas'); root.mkdir(parents=True,exist_ok=True)
files={
'GCST006624_SBP.txt.gz':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006624/Evangelou_30224653_SBP.txt.gz',
'GCST006630_DBP.txt.gz':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006630/Evangelou_30224653_DBP.txt.gz',
'GCST90000060_HTN.txt':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST900010000/GCST90000060/BP-ICE_EUR_HTN_15-04-2020.txt',
'GCST90018752_EAS_SBP.txt.gz':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018752/GCST90018752_buildGRCh37.tsv.gz',
}
# Correct the hypertension archive path after metadata lookup.
files['GCST90000060_HTN.txt']='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000060/BP-ICE_EUR_HTN_15-04-2020.txt'
def fetch(item):
 name,url=item; path=root/name
 if not path.exists():
  subprocess.run(['curl','--fail','--location','--retry','5','--retry-all-errors','--connect-timeout','30','--max-time','1200','--silent','--show-error',url,'-o',str(path)],check=True)
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
 return name,path.stat().st_size,h.hexdigest()
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
 for result in pool.map(fetch,files.items()): print(*result,flush=True)
