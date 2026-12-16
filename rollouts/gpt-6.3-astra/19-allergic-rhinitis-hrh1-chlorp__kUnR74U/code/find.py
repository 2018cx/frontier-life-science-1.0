import requests,concurrent.futures as c,json,os,re
from bs4 import BeautifulSoup as B
def get(pair):
 name,url=pair
 try:
  if not os.path.exists(name):
   r=requests.get(url,timeout=50);r.raise_for_status();open(name,'wb').write(r.content);open('sources','a').write(name+' '+r.url+'\n')
  return open(name,'rb').read()
 except Exception as e: print(name,e);return b''
def batch(d):
 with c.ThreadPoolExecutor(12) as p:return dict(zip(d,p.map(get,d.items())))
if __name__=='__main__':
 d={f'g{i}':'https://www.ncbi.nlm.nih.gov/gds/?term='+q.replace(' ','+')+'&size=100' for i,q in enumerate(['"allergic rhinitis" nasal challenge','"allergic rhinitis" single cell nasal','histamine endothelial cells','human trigeminal ganglion single cell'])}
 d.update({f't{i}':'https://clinicaltrials.gov/api/v2/studies?format=json&pageSize=200&query.term='+q.replace(' ','+')+'&filter.advanced=AREA%5BHasResults%5DYES' for i,q in enumerate(['chlorpheniramine','histamine nasal challenge','rhinitis cetirizine'])});d['pdb']='https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P35367';d['epa']='https://api.figshare.com/v2/articles?resource_doi=10.23645/epacomptox.6062623'
 for k,v in batch(d).items():
  if k.startswith('g'):
   for a in B(v,'html.parser').select('p.title a')[:30]:print(k,a['href'].split('=')[-1],a.text[:110])
  elif k.startswith('t') and v:
   for s in json.loads(v)['studies']:
    i=s['protocolSection']['identificationModule'];print(k,i['nctId'],i['briefTitle'][:95])
  else:print(k,v[:100])
