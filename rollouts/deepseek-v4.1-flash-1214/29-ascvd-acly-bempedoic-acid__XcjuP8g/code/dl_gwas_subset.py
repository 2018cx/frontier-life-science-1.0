import sys,requests,time,re; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Download manageable harmonised files for exact variant-level evidence
files={
 'GCST006307':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006307/harmonised/29404214-GCST006307-EFO_0004611.h.tsv.gz',
 'GCST90018961':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018961/harmonised/GCST90018961.h.tsv.gz',
 'GCST005195':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005195/harmonised/29212778-GCST005195-EFO_0000378.h.tsv.gz',
 'GCST90132315':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132315/harmonised/GCST90132315.h.tsv.gz',
}
outdir='/app/data/raw/gwas'; import os; os.makedirs(outdir,exist_ok=True)
for sid,u in files.items():
 p=f'{outdir}/{sid}.h.tsv.gz'
 if os.path.exists(p) and os.path.getsize(p)>1000000: print('exists',sid,os.path.getsize(p)); continue
 for i in range(8):
  try:
   with requests.get(u,timeout=300,stream=True) as r:
    r.raise_for_status(); total=0
    with open(p,'wb') as f:
     for chunk in r.iter_content(1024*1024): f.write(chunk); total+=len(chunk)
   print('downloaded',sid,total); break
  except Exception as e: print(sid,'retry',i,type(e).__name__,e); time.sleep(3)
