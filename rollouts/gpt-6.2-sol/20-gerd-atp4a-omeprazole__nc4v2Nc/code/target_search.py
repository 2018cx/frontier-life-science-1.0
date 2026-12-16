import concurrent.futures,requests,pathlib
from bs4 import BeautifulSoup as B
Q={
'bios-rabbit':'"Omeprazole Inhibits Acetylsalicylic Acid-Modified"',
'bios-bes':'"Sites of Reaction of the Gastric H,K-ATPase"',
'bios-ko':'"Stomachs of Mice Lacking"',
'bios-ome':'"omeprazole" AND "ATPase activity"',
'bios-3':'"omeprazole" AND "carbachol" AND "acid secretion"',
'bios-korea':'"omeprazole" AND "H+/K+-ATPase" AND "gastric"',
'bios-mut':'"omeprazole" AND "cysteine" AND "ATPase"',
'bios-wall':'"acid-induced transformation of omeprazole"',
'bios-scar':'"Scarff" AND "gastric acid secretion"'}
U={
 'blood-f5.jpg':'https://cdn.ncbi.nlm.nih.gov/pmc/blobs/657b/3236123/edd745d092b4/zh89991182360005.jpg',
 'blood-f4.jpg':'https://cdn.ncbi.nlm.nih.gov/pmc/blobs/657b/3236123/b9d8b4cccb9e/zh89991182360004.jpg',
 'plos-neo.xml':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0166207&type=manuscript',
 'jbc-cell.html':'https://www.cell.com/jbc/fulltext/S0021-9258(19)65913-2',
 'jbc-cell.pdf':'https://www.cell.com/jbc/pdf/S0021-9258(19)65913-2.pdf',
 'jbc-ko.html':'https://www.cell.com/jbc/fulltext/S0021-9258(19)79789-0',
 'ko-img':'https://ars.els-cdn.com/content/image/1-s2.0-S0021925819797890-gr1.jpg',
 'n6x':'https://data.rcsb.org/rest/v1/core/entry/6JXH'}
def f(k,u,params=None):
 try:
  r=requests.get(u,params=params,timeout=12);print(k,r.status_code,len(r.content),flush=True)
  if not r.ok:return
  if params is not None:
   j=r.json();print(k,j.get('totalHits'),[(w['accession'],w['title'],w.get('files')) for w in j.get('hits',[])][:18],flush=True)
  else:pathlib.Path('analysis/raw',k).write_bytes(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=15) as e:
 fs=[e.submit(f,k,'https://www.ebi.ac.uk/biostudies/api/v1/search',{'query':q,'pageSize':50}) for k,q in Q.items()]+[e.submit(f,k,u) for k,u in U.items()]
 for t in fs:t.result()
