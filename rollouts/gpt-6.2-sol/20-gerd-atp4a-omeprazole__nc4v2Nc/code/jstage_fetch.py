import requests,concurrent.futures,pathlib
urls={k:f'https://www.jstage.jst.go.jp/article/{v}/_pdf/-char/en' for k,v in {'rabbit-92-105.pdf':'fpj1944/92/2/92_2_105','rat-92-39.pdf':'fpj1944/92/1/92_1_39','topical-47-397.pdf':'jphs1951/47/4/47_4_397','na-46-35.pdf':'jphs1951/46/1/46_1_35','human-60-205.pdf':'aohc1988/60/2/60_2_205'}.items()}
urls.update({'elife-primary.html':'https://pmc.ncbi.nlm.nih.gov/articles/PMC6729629/','elife3.xml':'https://raw.githubusercontent.com/elifesciences/elife-article-xml/master/articles/elife-47701-v1.xml'})
def f(x):
 k,u=x
 for v in [u,u.replace('/_pdf/-char/en','/_pdf')]:
  try:
   r=requests.get(v,timeout=12); print(k,r.status_code,len(r.content),r.headers.get('content-type'),flush=True)
   if r.ok and (not k.endswith('.pdf') or r.content.startswith(b'%PDF')):
    pathlib.Path('analysis/raw',k).write_bytes(r.content);return
  except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,urls.items()))
