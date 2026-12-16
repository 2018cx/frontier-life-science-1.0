from pathlib import Path
import requests,concurrent.futures
p=Path('analysis'); base='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'
ids=[1467,2100,2107,2108,2109,2112,2113,2115]; urls={f'aid{i}.json':base+f'{i}/description/JSON' for i in ids}; urls.update({f'aid{i}.csv':base+f'{i}/CSV' for i in ids});
for n in (271756,164941,241251,282204):
 urls[f'GSE{n}.soft.txt']=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{n}&targ=gsm&view=quick&form=text'
def f(z):
 k,u=z
 try:
  r=requests.get(u,timeout=30);r.raise_for_status();(p/k).write_bytes(r.content);print(k,len(r.content),flush=True)
 except Exception as e: print(k,repr(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(12) as e: list(e.map(f,urls.items()))
