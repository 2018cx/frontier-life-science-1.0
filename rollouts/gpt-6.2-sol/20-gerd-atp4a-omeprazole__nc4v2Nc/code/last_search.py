import requests,concurrent.futures,pathlib
U={
 'elife.html':'https://elifesciences.org/articles/47701',
 'elife.xml':'https://raw.githubusercontent.com/elifesciences/elife-article-xml/master/articles/elife-47701-v2.xml',
 'nature-tab2.html':'https://www.nature.com/articles/s41586-018-0003-8/tables/2',
 'jbcx.html':'https://jbc.org/article/S0021-9258(19)65913-2/fulltext',
 'jbcx2.html':'https://www.jbc.org/action/showFullText?pii=S0021-9258%2819%2965913-2',
 'jbc-static.jpg':'https://ars.els-cdn.com/content/image/1-s2.0-S0021925819659132-gr001.jpg',
 'jbc-static2.jpg':'https://ars.els-cdn.com/content/image/1-s2.0-S0021925819659132-f001.jpg',
 'jstage.xml':'https://api.jstage.jst.go.jp/searchapi/do?service=3&article=omeprazole&abst=ATPase&count=40',
 's2.json':'https://api.semanticscholar.org/graph/v1/paper/DOI:10.1074/jbc.272.36.22438?fields=title,openAccessPdf',
 'pubs.xml':'https://api.core.ac.uk/v3/search/works?q=title%3A%22Sites%20of%20Reaction%20of%20the%20Gastric%22',
 'xlink.json':'https://api.crossref.org/works?query.bibliographic=omeprazole%20K%20ATPase%20isolated%20enzyme%20activity%20inhibition%20pH%20ATPase&rows=20&select=title,link,DOI,alternative-id',
 'pat-wo':'https://data.epo.org/publication-server/rest/v1.0/publication-dates/19800305/patents/EP0005129NWA1/document.html',
}
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=12); print(k,r.status_code,len(r.content),r.headers.get('content-type'),flush=True)
  if r.ok:pathlib.Path('analysis/raw',k).write_bytes(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,U.items()))
