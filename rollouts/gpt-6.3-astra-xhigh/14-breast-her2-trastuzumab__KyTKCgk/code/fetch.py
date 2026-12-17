from concurrent.futures import ThreadPoolExecutor
import requests, pathlib, sys, hashlib, os, gzip
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
base='https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/'
urls={x+'.gz':base+x+'.gz' for x in ['Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes','Gistic2_CopyNumber_Gistic2_all_data_by_genes','HiSeqV2','RPPA','clinicalMatrix']}
for x in ['1N8Z','6OGE','1FVD']:
 urls[x+'.pdb']='https://files.rcsb.org/download/'+x+'.pdb'
urls['P04626.fasta']='https://rest.uniprot.org/uniprotkb/P04626.fasta'
urls['1n8z-sf.cif.gz']='https://files.rcsb.org/download/1n8z-sf.cif.gz'
urls['thera.csv']='https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/downloads/Thera-SAbDab_SeqStruc_OnlineDownload.csv'
def geo(x):
 return 'https://ftp.ncbi.nlm.nih.gov/geo/series/'+x[:-3]+'nnn/'+x+'/matrix/'+x+'_series_matrix.txt.gz'
for x in ['GSE50948','GSE130786','GSE130787','GSE66305','GSE15043']:
 urls[x+'.gz']=geo(x)
def get(it):
 name,url=it
 path=Path('raw',name)
 try:
  if not path.exists():
   with requests.get(url,stream=True,timeout=65) as r:
    if r.status_code!=200: print(name,r.status_code,r.headers.get('Content-Length'),flush=True);return
    with open(str(path)+'.part','wb') as f:
     for b in r.iter_content(1024*512): f.write(b)
    Path(str(path)+'.part').rename(path)
  digest=hashlib.file_digest(path.open('rb'),'sha256').hexdigest()
  print(name,path.stat().st_size,digest[:8],path.open('rb').read(20),flush=True)
  with open('sources.tsv','a') as f: print(name,url,digest,sep='\t',file=f)
 except Exception as e: print(name,str(e)[:180],flush=True)
def batch(u):
 with ThreadPoolExecutor(8) as ex: list(ex.map(get,u.items()))
if __name__=='__main__': batch(urls if len(sys.argv)==1 else dict(zip(sys.argv[1::2],sys.argv[2::2])))
