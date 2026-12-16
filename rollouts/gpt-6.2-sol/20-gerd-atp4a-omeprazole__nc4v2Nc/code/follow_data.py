import requests,concurrent.futures,pathlib,xml.etree.ElementTree as E
U={
'okabe.pdf':'https://www.jstage.jst.go.jp/article/jphs1951/40/2/40_2_239/_pdf/-char/en',
'sewing.html':'https://gut.bmj.com/content/24/6/557',
'sewing.pdf':'https://gut.bmj.com/content/24/6/557.full.pdf',
'jstage2.xml':'https://api.jstage.jst.go.jp/searchapi/do?service=3&article=omeprazole&abst=carbachol&count=50',
'jstage3.xml':'https://api.jstage.jst.go.jp/searchapi/do?service=3&article=omeprazole&abst=pentagastrin&count=50',
'jstage4.xml':'https://api.jstage.jst.go.jp/searchapi/do?service=3&article=omeprazole&abst=secretagogue&count=50',
'jstage5.xml':'https://api.jstage.jst.go.jp/searchapi/do?service=3&article=omeprazole&abst=vesicles&count=50',
'gut-lind.html':'https://gut.bmj.com/content/24/4/270',
'gut-lind.pdf':'https://gut.bmj.com/content/24/4/270.full.pdf',
'pat-bes':'https://data.epo.org/publication-server/rest/v1.0/publication-dates/20000607/patents/EP1005863NWA1/document.html'
}
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=12); print(k,r.status_code,len(r.content),r.headers.get('content-type'),flush=True)
  if r.ok:pathlib.Path('analysis/raw',k).write_bytes(r.content)
  if k.startswith('jstage') and r.ok:
   for e in E.fromstring(r.content):
    if e.tag.endswith('entry'):print(k,[(x.text,x.attrib) for x in e if x.tag.split('}')[-1] in ['title','link']],flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,U.items()))
