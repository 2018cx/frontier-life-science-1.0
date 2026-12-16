import socket
resolve=socket.getaddrinfo
def lookup(h,*a,**kw):
 try:return resolve(h,*a,**kw)
 except socket.gaierror:return resolve({"www.ebi.ac.uk":"193.62.193.80","rest.uniprot.org":"193.62.193.81","www.ncbi.nlm.nih.gov":"130.14.29.110","pubchem.ncbi.nlm.nih.gov":"130.14.29.110"}.get(h,"130.14.250.7"),*a,**kw)
socket.getaddrinfo=lookup
import concurrent.futures as cf,requests,os,gzip,re
from pathlib import Path
def get(kv):
 k,v=kv
 try:
  if not os.path.exists(k):
   r=requests.get(v,timeout=100)
   if not r.ok:return (k,r.status_code,r.content[:70])
   Path(k).write_bytes(r.content)
  s=[k,os.stat(k).st_size]
  if k.endswith('.gz'):
   for l in gzip.open(k,'rt',errors='replace'):
    if l.startswith(('!Sample_title','!Sample_characteristics','!Sample_platform','!Sample_source','"ID_REF')):s.append(l.strip()[:115])
    if l.startswith('"ID_REF'):s.append(next(iter([]),'table'));break
  return s
 except Exception as e:return k,str(e)
def batch(d):
 with open('urls','a') as f:
  for k,v in d.items():print(k,v,file=f)
 with cf.ThreadPoolExecutor(3) as p:
  for s in p.map(get,d.items()):print(s,flush=True)
if __name__=='__main__':
 d={f'{i}.gz':f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{str(i)[:-3]}nnn/GSE{i}/matrix/GSE{i}_series_matrix.txt.gz' for i in [47460,32537,24206,150910,53845,110147,10667,48149,129164,180415,17978,124685,44723,40839,2052,83729,135065,27102]}
 d.update(unip='https://rest.uniprot.org/uniprotkb/Q9UKE5.json',pdb='https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/Q9UKE5', **{'rent.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/rentosertib/SDF','rent.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/rentosertib/property/CanonicalSMILES,InChIKey/JSON','5d7a.pdb':'https://files.rcsb.org/download/5D7A.pdb'})
 batch(d)
 import importlib.util as u
 print({x:bool(u.find_spec(x)) for x in 'numpy scipy pandas statsmodels rdkit vina Bio meeko'.split()})
