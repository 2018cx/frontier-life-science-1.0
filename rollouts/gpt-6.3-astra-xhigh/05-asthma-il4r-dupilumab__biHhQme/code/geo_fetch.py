from fetch import *
import re
jobs=[]
for f in sys.argv[1:]:
 g='GSE'+f;url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/'
 for p in ['matrix','suppl']:
  for name in re.findall(r'href="(GSE[^\"]+gz)"',(raw/f'{g}_{p}.html').read_text()):
   jobs.append(name.replace('_series_matrix.txt','')+' '+url+p+'/'+name)
run(jobs,6)
