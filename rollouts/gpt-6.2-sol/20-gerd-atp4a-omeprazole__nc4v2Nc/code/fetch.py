import concurrent.futures,requests,pathlib
raw=pathlib.Path('analysis/raw')
urls={
'bes.pdf':'https://www.jbc.org/article/S0021-9258(19)65913-2/pdf',
'bes.html':'https://www.jbc.org/article/S0021-9258(19)65913-2/fulltext',
'bes2.pdf':'https://www.sciencedirect.com/science/article/pii/S0021925819659132/pdfft?isDTMRedir=true&download=true',
'gland.pdf':'https://downloads.hindawi.com/journals/cjgh/1994/937679.pdf',
'gland2.pdf':'https://onlinelibrary.wiley.com/doi/pdf/10.1155/1994/937679',
'gland3.pdf':'https://pdfs.semanticscholar.org/',
'5ylu.cif':'https://files.rcsb.org/download/5YLU.cif',
'ome.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/4594/SDF',
}
def fetch(x):
 name,u=x
 try:
  r=requests.get(u,timeout=18); print(name,r.status_code,len(r.content),r.headers.get('content-type'),flush=True)
  if r.ok and len(r.content)>1000:(raw/name).write_bytes(r.content)
 except Exception as e: print(name,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(fetch,urls.items()))
