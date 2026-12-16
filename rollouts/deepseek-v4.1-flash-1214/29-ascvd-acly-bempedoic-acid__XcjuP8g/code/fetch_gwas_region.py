import sys,requests,time,os; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Known pinned harmonised European-ancestry GCST IDs and GRCh37-ish loci; download only ACLY region using HTTP Range if server supports range on gz? gzip cannot random access; fetch full compact files if reasonable.
# First query file metadata/listing and sizes with retries.
studies={
 'GCST006307':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006307/harmonised/',{'chr':17,'start':40015000,'end':40095000}),
 'GCST90018961':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018961/harmonised/',{'chr':17,'start':40015000,'end':40095000}),
 'GCST90132315':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132315/harmonised/',{'chr':17,'start':40015000,'end':40095000}),
 'GCST005195':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005195/harmonised/',{'chr':17,'start':40015000,'end':40095000})}
for sid,(base,reg) in studies.items():
 for i in range(5):
  try:
   r=requests.get(base,timeout=60); r.raise_for_status(); break
  except Exception as e: time.sleep(2)
 import re
 links=re.findall(r'href="([^"]+)"',r.text)
 print('\n',sid,len(links),links[5:])
