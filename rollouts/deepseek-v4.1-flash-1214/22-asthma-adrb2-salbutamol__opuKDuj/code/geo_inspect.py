import net,requests,re
for gse in ['GSE58434','GSE52778','GSE18038','GSE63744','GSE38003','GSE146377','GSE146374','GSE94335']:
 prefix=gse[:-3]+'nnn'
 base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}'
 print('\n###',gse)
 for suffix in ['/suppl/','/matrix/','/']:
  r=requests.get(base+suffix,timeout=30)
  if r.status_code==200:
   names=re.findall(r'href="([^"]+)"',r.text)
   print(suffix,[n for n in names if not n.startswith('?')][:30])
