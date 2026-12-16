import requests,time
from pathlib import Path
u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def nc(e,p):
 r=requests.get(u+e+'.fcgi',params={'db':'clinvar',**p},timeout=30);r.raise_for_status();time.sleep(.4);return r
for name,term in [('disease','PKLR[gene] AND "Pyruvate kinase deficiency of red cells"'),('gene','PKLR[gene]'),('variants','PKLR[gene] AND ("1529G>A" OR "1456C>T" OR "1154G>A" OR "994G>A")')]:
 d=nc('esearch',{'term':term,'retmode':'json','retmax':1000}).json()['esearchresult'];print(name,d['count'],d['idlist'][:8]);Path(f'data/{name}_ids').write_text(','.join(d['idlist']))
 if name=='disease':
  ids=d['idlist'];
  for i in range(0,len(ids),30):
   r=nc('efetch',{'id':','.join(ids[i:i+30]),'rettype':'vcv','retmode':'xml','is_variationid':'true'});print(i,len(r.content),r.text[:145].strip());Path(f'data/clin_{i}.xml').write_bytes(r.content)
