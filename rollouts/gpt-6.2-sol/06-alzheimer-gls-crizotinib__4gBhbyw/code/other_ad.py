from fetch import fetch
from concurrent.futures import ThreadPoolExecutor
p=[]
for a,tail in [('GSE84422','-GPL570'),('GSE28146',''),('GSE48350',''),('GSE109887','')]:
 u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/matrix/{a}{tail}_series_matrix.txt.gz?download=1';p.append((a+'.gz',u))
with ThreadPoolExecutor() as e:list(e.map(fetch,p))
