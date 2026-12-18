import requests,re,pathlib
s=requests.Session()
for kind in ['ProteinOverview','SeqDomDetails']:
 try:
  r=s.post('https://www.imgt.org/3Dstructure-DB/cgi/3Dquery.cgi',data={'PDBCode':'10265','type-result':kind,'submit':'Search'},timeout=120)
  print(kind,r.status_code,len(r.content),r.url)
  pathlib.Path('/app/data/imgt_10265_'+kind+'.html').write_text(r.text)
  t=re.sub(r'\s+',' ',re.sub(r'<[^>]+>',' ',r.text))
  print(t[:32000])
 except Exception as e:print(kind,type(e).__name__,e)
