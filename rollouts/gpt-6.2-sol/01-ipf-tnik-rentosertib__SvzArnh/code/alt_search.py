import requests,concurrent.futures,pathlib,re
D=pathlib.Path('data'); u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/GSE136831_RawCounts_Sparse.mtx.gz'; h='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831&targ=self&form=text&view=quick'
urls={ 'ucsc_conf':'https://cells.ucsc.edu/cellbrowser.conf','ucsc_root':'https://cells.ucsc.edu/','sc_quick':h,'sc_ipfcellatlas':'https://www.ipfcellatlas.com/', 'sc_count_http':u.replace('https:','http:'), 'sc_count_hub':u.replace('ftp.ncbi.nlm.nih.gov','ftp-ncbi-nlm-nih-gov.translate.goog'), 'sc_count_download':'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE136831&format=file&file=GSE136831%5FRawCounts%5FSparse%2Emtx%2Egz', 'sc_count_geoftp':u+'?download=1','sc_count_950':u,'sc_count_951':u+'?try=2','sc_count_952':u+'?part=1','sc_count_953':u.replace('/geo/','//geo/'),'sc_count_ipv4':u.replace('ftp.ncbi.nlm.nih.gov','ftp-legacy.ncbi.nlm.nih.gov'), 'search_tnik':'https://www.ncbi.nlm.nih.gov/gds/?term=(TNIK%5BTitle%5D+OR+rentosertib%5BTitle%5D+OR+INS018%5BTitle%5D)+AND+gse%5BETYP%5D'}
def f(x):
 k,url=x
 try:
  hdr={'Range':'bytes=4000000-7999999'} if 'sc_count' in k else {};r=requests.get(url,headers=hdr,timeout=10); print(k,r.status_code,len(r.content),r.url,r.headers.get('Content-Range'),flush=True)
  if r.ok:(D/k).write_bytes(r.content)
 except Exception as e:print(k,e,flush=True)
list(concurrent.futures.ThreadPoolExecutor().map(f,urls.items()))
