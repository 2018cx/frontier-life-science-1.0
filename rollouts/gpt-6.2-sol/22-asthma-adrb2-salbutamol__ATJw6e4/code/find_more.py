import requests,concurrent.futures,json,pathlib
p=pathlib.Path('data/raw'); params={}
for k,q in {'slice1':'("precision-cut lung slices" OR "precision cut lung slices" OR "bronchial rings") AND ("airway narrowing" OR "bronchodilator" OR "airway smooth muscle" OR histamine) AND types.resourceTypeGeneral:Dataset','slice2':'("airway relaxation" OR "airway hyperresponsiveness" OR "airway contractility") AND ("isoproterenol" OR "formoterol" OR "beta2" OR "ADRB2" OR "salbutamol") AND types.resourceTypeGeneral:Dataset','cAMP':'("salbutamol" OR "albuterol" OR "adrenergic receptor") AND ("cAMP" OR "Gs" OR "functional selectivity" OR "biased agonism") AND types.resourceTypeGeneral:Dataset'}.items(): params[k]=('https://api.datacite.org/dois',{'query':q,'page[size]':100})
for k,q in {'dry1':'precision cut lung slices bronchoconstriction','dry2':'salbutamol beta adrenergic cAMP','dry3':'airway smooth muscle formoterol isoproterenol'}.items(): params[k]=('https://datadryad.org/api/v2/search',{'q':q,'per_page':40})
for k,q in {'fig3':'salbutamol cAMP','fig4':'isoproterenol airway smooth muscle','fig5':'precision-cut lung slices bronchoconstriction','fig6':'adrenergic receptor cAMP'}.items():params[k]=('https://api.figshare.com/v2/articles/search',{'search_for':q,'limit':60})
def f(kv):
 k,(u,a)=kv
 try:
  r=requests.post(u,json=a,timeout=12) if k.startswith('fig') else requests.get(u,params=a,timeout=12);j=r.json();(p/('find_'+k)).write_bytes(r.content)
  if k.startswith('fig'): return k,[(z['id'],z['title']) for z in j][:40]
  if k.startswith('dry'): return k,[(z['identifier'],z['title']) for z in j['_embedded']['stash:datasets']][:40]
  return k,[(z['id'],z['attributes']['titles'][0]['title']) for z in j['data'] if not z['id'].startswith(('10.2210','10.7270','10.5452'))]
 except Exception as e:return k,str(e)
for k,x in concurrent.futures.ThreadPoolExecutor().map(f,params.items()):print(k,x,flush=True)
