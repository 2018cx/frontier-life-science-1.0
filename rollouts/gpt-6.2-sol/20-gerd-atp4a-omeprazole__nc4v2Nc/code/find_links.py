import requests,concurrent.futures,re
from bs4 import BeautifulSoup
q='"omeprazole" "acetylsalicylic" "937679" pdf'
qs={'google':('https://www.google.com/search',{'q':q,'gbv':1}),'bing':('https://www.bing.com/search',{'q':q}),'ddg':('https://html.duckduckgo.com/html/',{'q':q}),'yahoo':('https://search.yahoo.com/search',{'p':q}),'brave':('https://search.brave.com/search',{'q':q}),'data':('https://api.datacite.org/dois',{'query':'omeprazole histamine gastric','page[size]':10})}
def f(x):
 k,(u,p)=x
 try:
  r=requests.get(u,params=p,timeout=10,headers={'User-Agent':'Mozilla/5.0'}); s=BeautifulSoup(r.text,'html.parser'); print(k,r.status_code,len(r.content),s.get_text(' ',strip=True)[:400],[(a.get_text(' ',strip=True)[:90],a.get('href')) for a in s.find_all('a') if ('http' in str(a.get('href')) or a.find('h3'))][:25],flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,qs.items()))
