import requests,re,concurrent.futures, pathlib, json
D=pathlib.Path('/app/data'); ftp='https://ftp.ncbi.nlm.nih.gov/geo/'
j=json.loads((D/'fibro_tgf.txt').read_text()); gs=['GSE'+i[3:] for i in j['esearchresult']['idlist']]; gs=[x.replace('GSE0','GSE',1) for x in gs]
urls={g:('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',{'acc':g,'targ':'self','form':'text','view':'quick'}) for g in gs[:40]}
urls.update({'8zml-validation.xml.gz':('https://files.rcsb.org/pub/pdb/validation_reports/zm/8zml/8zml_validation.xml.gz',{}),'8zml-sf.cif':('https://files.rcsb.org/download/8zml-sf.cif',{}),'GSE136831_meta_alt':(ftp+'series/GSE136nnn/GSE136831/suppl/GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz',{'d':'a'}),'GSE136831_count_alt':(ftp+'series/GSE136nnn/GSE136831/suppl/GSE136831_RawCounts_Sparse.mtx.gz',{'d':'a'}), 'GSE47460_suppl':(ftp+'series/GSE47nnn/GSE47460/suppl/',{}),'GSE32537_suppl':(ftp+'series/GSE32nnn/GSE32537/suppl/',{})})
def f(kv):
 k,(url,p)=kv
 try:
  if k in gs:
   r=requests.get(url,params=p,timeout=15); print(k,r.status_code, next((x[16:].strip() for x in r.text.splitlines() if x.startswith('!Series_title = ')),''),flush=True); return
  with requests.get(url,params=p,stream=True,timeout=70) as r:
   print(k,r.status_code,r.headers.get('Content-Length'),flush=True)
   if not r.ok:return
   with open(D/(k+'.part'),'wb') as w:
    for c in r.iter_content(1024*1024):w.write(c)
   (D/(k+'.part')).rename(D/k)
 except Exception as e: print(k,e,flush=True)
list(concurrent.futures.ThreadPoolExecutor(22).map(f,urls.items()))
