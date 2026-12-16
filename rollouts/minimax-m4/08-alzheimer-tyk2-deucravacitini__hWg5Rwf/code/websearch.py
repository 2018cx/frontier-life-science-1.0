import sys,urllib.parse
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
q=' '.join(sys.argv[1:])
for base in ['https://www.google.com/search?q=','https://www.bing.com/search?q=','https://html.duckduckgo.com/html/?q=']:
 try:
  r=requests.get(base+urllib.parse.quote(q),headers={'User-Agent':'Mozilla/5.0'},timeout=30)
  print('URL',base,r.status_code,len(r.text));open('/app/analysis/search_'+base.split('/')[2]+'.html','w').write(r.text)
  from bs4 import BeautifulSoup
  soup=BeautifulSoup(r.text,'html.parser')
  for a in soup.find_all('a',href=True):
   t=' '.join(a.get_text(' ',strip=True).split()); h=a['href']
   if t and len(t)>20: print(t[:180],h[:300])
  break
 except Exception as e: print('ERR',e)
