from fetch import *
from bs4 import BeautifulSoup
import urllib.parse as p
terms=['hypothalamus LPS','incision pain skin','carrageenan pain','sunburn skin UVB','brain endothelial LPS','preoptic fever','inflammatory pain DRG','acute pain dental']
list(ThreadPoolExecutor(5).map(fetch,[('s'+str(i),'https://www.ncbi.nlm.nih.gov/gds/?term='+p.quote_plus(t)) for i,t in enumerate(terms)]))
for i,t in enumerate(terms):
 print(t)
 if os.path.exists('s'+str(i)):
  for e in BeautifulSoup(open('s'+str(i)),'html.parser').select('.rprt')[:12]:
   import re
   print(re.findall('GSE[0-9]+',e.get_text())[:1],e.select_one('.title').get_text()[:105])
