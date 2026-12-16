import requests,concurrent.futures as cf, pathlib,sys
def fetch(item):
 f,url=item
 try:
  r=requests.get(url,timeout=35);print(f,r.status_code,len(r.content),flush=True)
  if r.ok:pathlib.Path(f).write_bytes(r.content)
 except Exception as e:print(e)
def run(d):
 with cf.ThreadPoolExecutor(8) as pool:list(pool.map(fetch,d.items()))
if __name__=='__main__':run({'aak.json':'https://rest.uniprot.org/uniprotkb/Q2M2I8.json','pdbe.json':'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/Q2M2I8','drug.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/44205240/SDF','counts.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147507/suppl/GSE147507_RawReadCounts_Human.tsv.gz','blood':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157103/suppl/','nasal':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152075/suppl/'})
