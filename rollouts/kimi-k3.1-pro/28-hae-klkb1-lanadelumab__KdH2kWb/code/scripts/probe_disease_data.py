import requests,json,pathlib,concurrent.futures
s=requests.Session()
queries=[
 ('geo','angioedema'),('geo','hereditary angioedema'),('geo','kallikrein AND bradykinin'),('geo','SERPING1 AND bradykinin'),('geo','KLKB1 AND angioedema'),('geo','kininogen AND kallikrein'),
 ('pcassay','lanadelumab'),('pcassay','DX-2930'),('pcassay','S6C4R2'),('pcassay','plasma kallikrein AND (inhibition OR inhibitor)'),('pcassay','kallikrein AND kininogen'),('pcassay','kallikrein AND bradykinin')]
def run(x):
 db,q=x
 try:
  r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':db,'term':q,'retmode':'json','retmax':200},timeout=60)
  pathlib.Path(f'/app/data/{db}_search_{q.replace(" ","_")[:40]}.json').write_text(r.text)
  d=r.json()['esearchresult'];print(db,q,r.status_code,d.get('count'),d.get('querytranslation'));print('IDS',d.get('idlist'))
 except Exception as e:print(db,q,type(e).__name__,e)
with concurrent.futures.ThreadPoolExecutor(max_workers=1) as ex:list(ex.map(run,queries))
