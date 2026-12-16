import sys,requests,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
pairs=[('rs4796729','rs9912300')]
for p in pairs:
 for server in ['https://rest.ensembl.org','https://grch37.rest.ensembl.org']:
  try:
   r=requests.get(f'{server}/ld/human/pairwise/{p[0]}/{p[1]}',params={'population_name':'1000GENOMES:phase_3:CEU'},timeout=30)
   print(server,p,r.status_code,len(r.content),r.text[:500])
  except Exception as e: print(server,type(e).__name__,e)
