import concurrent.futures,requests,pathlib
from bs4 import BeautifulSoup as B
U={
'jstage6.xml':'https://api.jstage.jst.go.jp/searchapi/do?service=3&article=omeprazole&abst=covalent&count=50',
'jstage7.xml':'https://api.jstage.jst.go.jp/searchapi/do?service=3&article=omeprazole&abst=cysteine&count=50',
'im.json':'https://api.crossref.org/works?query.bibliographic=Im%20Sih%20Blakeman%20McGrath%20omeprazole%204591%20ATPase&rows=2&select=title,DOI,link,alternative-id',
'so.json':'https://api.crossref.org/works?query.bibliographic=Shin%20Sachs%20omeprazole%20cysteine%20binding%20protein%20gastric%20H%20ATPase%20covalent&rows=15&select=title,DOI,link,alternative-id',
'kstudy.json':'https://api.crossref.org/works?query.bibliographic=Highly%20purified%20gastric%20H%20K%20ATPase%20proton%20transport%20Sachs%201976&rows=3&select=title,DOI,link,alternative-id',
}
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=10);print(k,r.status_code,len(r.content),flush=True)
  if not r.ok:return
  pathlib.Path('analysis/raw',k).write_bytes(r.content)
  if k.endswith('.json'):
   for i in r.json()['message']['items']:print(k,i.get('title'),i.get('DOI'),i.get('alternative-id'),[l['URL'] for l in i.get('link',[])],flush=True)
  else:
   print(k,[(w.text,w.next_sibling) for w in B(r.content,'xml').find_all('title')],flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,U.items()))
