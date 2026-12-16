import concurrent.futures,requests,pathlib
raw=pathlib.Path('analysis/raw')
urls={}
for typ in ('gr','fig','fx'):
 for i in range(1,10):
  urls[f'bes-{typ}{i}.jpg']=f'https://ars.els-cdn.com/content/image/1-s2.0-S0021925819659132-{typ}{i}.jpg'
urls.update({
'bes-asset.pdf':'https://www.sciencedirect.com/science/article/pii/S0021925819659132/pdf',
'bes-jbc-1.jpg':'https://www.jbc.org/cms/asset/figures/S0021925819659132/gr1.jpg',
'bes-cover.txt':'https://api.elsevier.com/content/article/pii/S0021925819659132?httpAccept=text/plain',
'g-wiley-1.jpg':'https://onlinelibrary.wiley.com/cms/asset/figure/10.1155/1994/937679-fig-0001-m.png',
'g-wiley2.pdf':'https://onlinelibrary.wiley.com/doi/epdf/10.1155/1994/937679',
'g-wiley3.pdf':'https://onlinelibrary.wiley.com/doi/pdfdirect/10.1155/1994/937679',
'g-hindawi.pdf':'https://www.hindawi.com/journals/cjgh/1994/937679.pdf',
'g-archive.pdf':'https://downloads.hindawi.com/archive/1994/937679.pdf',
'g-wileypdf.pdf':'https://downloads.hindawi.com/journals/cjgh/1994/937679.pdf?download=1',
})
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=7); t=r.headers.get('Content-Type','');
  if r.ok and 'html' not in t: (raw/k).write_bytes(r.content); print(k,r.status_code,len(r.content),t,flush=True)
  elif not 'els-cdn' in u: print(k,r.status_code,flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=18) as ex:list(ex.map(f,urls.items()))
