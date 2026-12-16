from pathlib import Path
import concurrent.futures,requests,re
p=Path('analysis'); urls={}
for i in (1467,2100,2107,2108,2109,2112,2113,2115):
 for v in (['https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{i}/CSV?sid=11114003','https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data/{a:07}_{b:07}/{i}.csv.gz']):
  h=(i-1)//1000; u=v.format(i=i,a=h*1000+1,b=(h+1)*1000); urls[f'raw{i}'+('.gz' if 'ftp' in u else '.csv')]=u
for u in re.findall(r'!Sample_supplementary_file_1 = (ftp[^\r\n ]+txt.gz)',(p/'GSE241251.soft.txt').read_text()): urls[u.split('/')[-1]]=u.replace('ftp:','https:')
def f(z):
 k,u=z
 try:
  with requests.get(u,timeout=25,stream=True) as r:
   r.raise_for_status(); (p/k).write_bytes(r.content); print(k,(p/k).stat().st_size,flush=True)
 except Exception as e: print(k,repr(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(9) as e: list(e.map(f,urls.items()))
