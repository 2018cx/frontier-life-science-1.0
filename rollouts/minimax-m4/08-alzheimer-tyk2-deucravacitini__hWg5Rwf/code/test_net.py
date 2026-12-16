import sys; sys.path.insert(0,'/app/analysis'); import net; net.install(); import requests
for u in ['https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=TDP-43&retmode=json&retmax=5','https://www.ebi.ac.uk/']:
 try:
  r=requests.get(u,timeout=30); print(r.status_code,len(r.content),r.text[:300])
 except Exception as e: print(type(e),e)
