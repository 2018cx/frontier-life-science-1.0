import concurrent.futures,requests
from bs4 import BeautifulSoup
U={
'bing-sp':'https://www.bing.com/search?q=Spicer+achlorhydria+ATPase&setlang=en-US&cc=us',
'bing-ap':'https://www.bing.com/search?q=ATP4A+R703C+achlorhydria+JCI&setlang=en-US&cc=us',
'ct':'https://clinicaltrials.gov/api/v2/studies?query.term=omeprazole%20AND%20intragastric%20pH&filter.advanced=AREA%5BHasResults%5Dtrue&pageSize=50',
'else-pdf':'https://api.elsevier.com/content/article/pii/S0021925819659132?httpAccept=application/pdf',
'else-full':'https://api.elsevier.com/content/article/pii/S0021925819659132?view=FULL',
'else-asset':'https://ars.els-cdn.com/content/image/1-s2.0-S0021925819659132-gr1_lrg.jpg',
'else-asset2':'https://ars.els-cdn.com/content/image/1-s2.0-S0021925819659132-fx1_lrg.jpg',
'else-asset3':'https://www.sciencedirect.com/science/article/pii/S0021925819659132',
'chemrx':'https://api.crossref.org/works?query.bibliographic=ATP4A%20R703C%20McKenna%20Calvete&rows=5&select=title,link,alternative-id',
'datacite':'https://api.datacite.org/dois?query=ATP4A%20gastric%20H%20K%20ATPase&sort=relevance&page%5Bsize%5D=25',
'eba':'https://www.ebi.ac.uk/biostudies/api/v1/search?query=omeprazole+gastric',
'gwas':'https://www.ebi.ac.uk/gwas/api/search/downloads/full'
}
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=15,stream=k=='gwas'); t=r.headers.get('Content-Type',''); print(k,r.status_code,r.headers.get('Content-Length'),t,flush=True)
  if not r.ok:return
  if k.startswith('bing'):
   bs=BeautifulSoup(r.text,'html.parser'); print(k,[(a.get_text(' ',strip=True),a.get('href')) for a in bs.select('li.b_algo h2 a')],flush=True)
  elif k=='ct':
   j=r.json(); print(k,[(w['protocolSection']['identificationModule']['nctId'],w['protocolSection']['identificationModule']['briefTitle']) for w in j['studies']],flush=True); open('analysis/raw/ct.json','wb').write(r.content)
  elif k=='chemrx':print(k,r.json()['message']['items'],flush=True)
  elif k=='datacite':print(k,[(v['id'],v['attributes']['titles'],v['attributes']['url']) for v in r.json()['data']],flush=True)
  elif k=='eba':print(k,r.text[:4500],flush=True)
  elif k!='gwas':open('analysis/raw/'+k,'wb').write(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,U.items()))
