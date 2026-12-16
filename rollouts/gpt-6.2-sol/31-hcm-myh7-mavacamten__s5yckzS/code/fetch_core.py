from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests, gzip, shutil
D=Path('/app/data/raw'); D.mkdir(parents=True,exist_ok=True)
P=['9GZ1','8QYQ','8QYR','9GZ2','9YP9','9YR7']
u={p+'.cif.gz':'https://files.rcsb.org/download/'+p+'.cif.gz' for p in P}
u.update({'XB2.cif':'https://files.rcsb.org/ligands/download/XB2.cif','mavacamten.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/SDF','MYH7.fasta':'https://rest.uniprot.org/uniprotkb/P12883.fasta','clinvar.vcf.gz':'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz','clinvar.vcf.gz.tbi':'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi'})
def get(it):
 f,url=it;p=D/f
 if not p.exists():
  with requests.get(url,stream=True,timeout=60) as z:
   z.raise_for_status()
   with p.with_suffix(p.suffix+'.part').open('wb') as h:shutil.copyfileobj(z.raw,h)
  p.with_suffix(p.suffix+'.part').rename(p)
 print(f,p.stat().st_size)
if __name__=="__main__":
 with ThreadPoolExecutor(max_workers=12) as e:list(e.map(get,u.items()))
