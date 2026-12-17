from fetch import *
for f in sys.argv[1:]:
 g='GSE'+f;url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/';run([f'{g}_{p}.html {url}{p}/' for p in ['matrix','suppl']]);
 for p in ['matrix','suppl']:
  import re
  if (raw/f'{g}_{p}.html').exists():print(g,p,re.findall(r'href="(GSE[^\"]+)"',(raw/f'{g}_{p}.html').read_text())[:15],flush=True)
