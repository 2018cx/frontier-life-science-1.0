from fetch import *
import re,gzip,json
ids=['GSE297761','GSE217561','GSE191054','GSE65931'];urls={}
for n in ids:
 url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{n[:-3]}nnn/{n}/';urls[n+'.html']=url+'suppl/';urls[n+'.txt']='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+n+'&targ=gsm&form=text&view=brief'
fetch(urls)
for n in ids:
 if (raw/(n+'.html')).exists():print(n,re.findall('href="([^"?]+(?:gz|tar|xlsx))"',(raw/(n+'.html')).read_text())[:8]);
 if (raw/(n+'.txt')).exists():print(n,[x for x in (raw/(n+'.txt')).read_text().splitlines() if x.startswith('!Sample_title')][:12])
