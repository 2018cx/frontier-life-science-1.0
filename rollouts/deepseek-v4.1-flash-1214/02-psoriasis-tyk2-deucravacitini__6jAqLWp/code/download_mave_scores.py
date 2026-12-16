import requests,urllib.parse,time
import net; net.install()
sets={
'base1':'urn:mavedb:00001270-a-1',
'base100':'urn:mavedb:00001270-a-6',
'base100_rep':'urn:mavedb:00001270-a-9',
'zasocitinib7nM':'urn:mavedb:00001270-a-3',
'zasocitinib1uM':'urn:mavedb:00001270-a-10',
'abundance':'urn:mavedb:00001271-a-1',
}
for name,urn in sets.items():
 enc=urllib.parse.quote(urn,safe='')
 u=f'https://api.mavedb.org/api/v1/score-sets/{enc}/scores'
 for i in range(4):
  try:
   r=requests.get(u,params={'start':0,'limit':30000},timeout=60); r.raise_for_status()
   if not r.text.startswith('accession,'): raise ValueError(r.text[:100])
   open(f'data/mave_{name}.csv','w').write(r.text); print(name,len(r.content),r.text.count('\n')-1); break
  except Exception as e: print('retry',name,type(e).__name__); time.sleep(1)
 else: raise RuntimeError(name)
