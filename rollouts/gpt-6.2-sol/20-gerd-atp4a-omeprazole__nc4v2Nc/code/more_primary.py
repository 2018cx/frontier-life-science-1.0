import requests,concurrent.futures,pathlib
U={
 'bind.html':'https://pmc.ncbi.nlm.nih.gov/articles/PMC7500594/',
 'acid-reg.html':'https://pmc.ncbi.nlm.nih.gov/articles/PMC3641282/',
 'rabbit-patent.json':'https://patents.google.com/xhr/query?url=q%3Domeprazole%2Bhistamine%2Bpentagastrin%2Bcarbachol&exp=',
 'eme.html':'https://pmc.ncbi.nlm.nih.gov/articles/PMC4458843/',
 'neo-data.docx':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0166207.s004&type=supplementary',
 'neo-data2.docx':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0166207.s005&type=supplementary',
 'pat-ome.html':'https://patents.google.com/patent/US4255431A/en',
 'bio-s.html':'https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC7500594',
 'k-struct.html':'https://www.nature.com/articles/'+__import__('json').load(open('analysis/raw/n6x'))['rcsb_primary_citation']['pdbx_database_id_DOI'].split('/')[1]
}
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=10); print(k,r.status_code,len(r.content),flush=True)
  if r.ok:pathlib.Path('analysis/raw',k).write_bytes(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,U.items()))
