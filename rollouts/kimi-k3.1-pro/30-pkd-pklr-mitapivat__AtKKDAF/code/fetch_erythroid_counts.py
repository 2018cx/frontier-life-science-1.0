from pathlib import Path
import requests,json,hashlib,tarfile,time
root=Path('/app/data/raw/geo');root.mkdir(exist_ok=True,parents=True)
urls=[
('GSE22552_RAW.tar','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE22nnn/GSE22552/suppl/GSE22552_RAW.tar'),
('GSE53635_RAW.tar','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53635/suppl/GSE53635_RAW.tar'),
('GSE280894_D12_counts.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280894/suppl/GSE280894_Transcript_D12.txt.gz'),
('GSE280894_series_matrix.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280894/matrix/GSE280894_series_matrix.txt.gz')]
for name,url in urls:
 dest=root/name
 if dest.exists() and dest.stat().st_size>100:
  print('existing',name,dest.stat().st_size,flush=True);continue
 for attempt in range(5):
  try:
   r=requests.get(url,timeout=180)
   if r.status_code!=200:raise RuntimeError(r.status_code)
   dest.write_bytes(r.content);print(name,len(r.content),hashlib.sha256(r.content).hexdigest(),flush=True);break
  except Exception as e:print(name,attempt,repr(e),flush=True);time.sleep(5)
 else:print('FAILED',name)
