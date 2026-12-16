import requests,concurrent.futures,urllib.parse
Q={
'r703':'A mouse model carrying the gastric ATPase ATP4A mutation Calvete gastric pH',
'humgen':'Exome sequencing identifies ATP4A gene mutation human gastric neuroendocrine tumors Calvete',
'ko2':'Scarff Judd Toh gastric H,K ATPase beta subunit deficient mice 1999',
'rat3':'omeprazole acid secretion pentagastrin histamine carbachol omeprazole Larsson 1983',
'wall':'Wallmark acid induced transformation omeprazole active inhibitor 1984',
'human2':'omeprazole 24-hour intragastric pH placebo randomized crossover primary',
'vono':'gastric H potassium ATPase source data K binding structure Abe 2019',
'vono2':'Crystal structures of the gastric proton pump Nature Abe 2018'}
D={'sp':'10.1074/jbc.M001558200','bes':'10.1074/jbc.272.36.22438','rabbit':'10.1155/1994/937679','blood':'10.1182/blood-2011-04-350082'}
def get(pair):
 k,v=pair
 if k in D: u='https://api.unpaywall.org/v2/'+urllib.parse.quote(v,safe='/'); p={'email':'dataresearch@research.org'}
 else:u='https://api.crossref.org/works';p={'query.bibliographic':v,'rows':4,'select':'title,link,alternative-id,DOI'}
 try:
  r=requests.get(u,params=p,timeout=15); j=r.json()
  if k in D:print(k,[(w.get('url'),w.get('url_for_pdf'),w.get('host_type')) for w in j.get('oa_locations',[])],flush=True)
  else:print(k,[(w.get('title'),w.get('DOI'),w.get('alternative-id'),[l['URL'] for l in w.get('link',[])]) for w in j.get('message',{}).get('items',[])],flush=True)
 except Exception as e:print(k,e,r.status_code if 'r'in locals() else '',flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:list(ex.map(get,{**D,**Q}.items()))
