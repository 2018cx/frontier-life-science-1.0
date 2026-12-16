import requests,concurrent.futures
q={
 'ko':'Spicer stomachs mice lacking gastric H K ATPase alpha subunit achlorhydria ciliated metaplasia',
 'ko_b':'Scarff gastric H K ATPase beta subunit knockout achlorhydria gastric acid',
 'thiol':'Besancon Simon Sachs Shin sites of reaction gastric ATPase extracytoplasmic thiol reagents 1997',
 'fell':'Fellenius Berglindh Sachs 1981 substituted benzimidazoles gastric acid secretion',
 'ome':'omeprazole isolated gastric glands histamine carbachol db-cAMP omeprazole acid secretion Fellenius Wallmark',
 'ome2':'wallmark brändström larsson evidence acid-induced transformation omeprazole active inhibitor gastric H K ATPase 1984',
 'human':'Omeprazole 24-hour intragastric acidity GERD randomized gastric pH omeprazole primary data',
}
def get(k,v):
 try:
  r=requests.get('https://api.crossref.org/works',params={'query.bibliographic':v,'rows':4,'select':'title,author,URL,link,published,alternative-id'},timeout=15)
  m=r.json()['message']['items']
  print(k,*[(x.get('title'),x.get('alternative-id'), x.get('link'), x.get('URL')) for x in m],sep='\n',flush=True)
 except Exception as e:print(k,e)
with concurrent.futures.ThreadPoolExecutor() as ex: list(ex.map(lambda kv:get(*kv),q.items()))
