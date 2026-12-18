from pathlib import Path
import requests,hashlib,time,json
root=Path('/app/data/raw')
urls=[
('clinvar','allele_gene.txt.gz','https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/allele_gene.txt.gz'),
('clinvar','allele_gene.txt.gz.md5','https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/allele_gene.txt.gz.md5'),
('clinvar','README','https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/README'),
('clinvar','gene_specific_summary.txt','https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/gene_specific_summary.txt'),
('geo','GSE53635_filelist.txt','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53635/suppl/filelist.txt'),
('geo','GSE289025_raw_count.csv.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289025/suppl/GSE289025_raw_count.csv.gz'),
('geo','GSE289025_series_matrix.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289025/matrix/GSE289025_series_matrix.txt.gz'),
('geo','GSE53635_series_matrix.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53635/matrix/GSE53635_series_matrix.txt.gz'),
]
log=[]
for sec,name,url in urls:
 p=root/sec/name;p.parent.mkdir(parents=True,exist_ok=True)
 for attempt in range(4):
  try:
   r=requests.get(url,timeout=180)
   if r.status_code==200:
    p.write_bytes(r.content);log.append({'file':str(p),'url':url,'sha256':hashlib.sha256(r.content).hexdigest(),'bytes':len(r.content)})
    print(name,r.status_code,len(r.content),flush=True);break
   print(name,attempt,r.status_code,flush=True)
  except Exception as e:print(name,attempt,repr(e),flush=True)
  time.sleep(3)
(root/'fetch_additional_log.json').write_text(json.dumps(log,indent=2))
