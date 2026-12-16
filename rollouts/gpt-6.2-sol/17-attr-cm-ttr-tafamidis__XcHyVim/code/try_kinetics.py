import requests,concurrent.futures
terms=['An additive destabilising effect of compound T60I and V122I substitutions in ATTRv amyloidosis','Blinded potency comparison of transthyretin kinetic stabilisers by subunit exchange in human plasma','Age-Related Oxidative Modifications of Transthyretin','Senile systemic amyloidosis affects 25%','Relationship of binding-site occupancy, transthyretin stabilisation']
def f(t):
 try:
  r=requests.post('https://api.figshare.com/v2/articles/search',json={'search_for':t,'limit':5},timeout=12)
  for j in r.json():
   print(j.get('id'),j.get('url_public_html'),j.get('url'),j.get('defined_type_name')); k=j.get('id')
   if not k:continue
   for u in (f'https://api.figshare.com/v2/articles/{k}?x=y',j.get('url_public_html')):
    x=requests.get(u,timeout=9); print(k,x.status_code,len(x.content));
    if x.ok: open(f'/app/data/raw/kin_{k}_'+('api' if '?x=y' in u else 'page'),'wb').write(x.content)
   break
 except Exception as e:print(t,e)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,terms))
