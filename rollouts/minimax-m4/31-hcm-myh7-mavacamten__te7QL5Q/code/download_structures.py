"""Download coordinate files and GEO matrices used by the report."""
import hashlib, json, os, time, requests
import netutil  # noqa: F401
OUT='/app/data'; PDB=OUT+'/pdb'; os.makedirs(PDB,exist_ok=True)
urls={}
for sid in ['9GZ2','9GZ1','9YP9','9YR7','8QYR','8QYQ','31GZ','31GY','9I8P','9TPJ','9TPK','9TPL','9YOP','9YRG','9YP4','9YRH','4PA0','4DB1','8ACT','8EFE','8EFH','8EFI']:
    urls[f'pdb/{sid}.cif']=f'https://files.rcsb.org/download/{sid}.cif'
urls['pdb/XB2.cif']='https://files.rcsb.org/ligands/download/XB2.cif'
urls['pdb/XB2_ideal.sdf']='https://files.rcsb.org/ligands/download/XB2_ideal.sdf'
urls['GSE249925_raw_counts.tsv.gz']='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE249nnn/GSE249925/suppl/GSE249925_20231208-For-GEO-Raw-Counts.tsv.gz'
urls['GSE180313_readcounts.txt.gz']='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180313/suppl/GSE180313_readcounts.txt.gz'
urls['GSE206978_raw_counts.tsv.gz']='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE206nnn/GSE206978/suppl/GSE206978_HCM_vs_stenosis_raw_counts.tsv.gz'
urls['GSE206978_sample_description.tsv.gz']='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE206nnn/GSE206978/suppl/GSE206978_Sample_description.tsv.gz'
urls['GSE326720_rsem_genes.csv.gz']='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326720/suppl/GSE326720_ALL.GRCm38_99.rsem.genes.results.csv.gz'

def sha(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for c in iter(lambda:f.read(1<<20),b''): h.update(c)
 return h.hexdigest()
manifest={}
for rel,u in urls.items():
 p=os.path.join(OUT,rel)
 if not (os.path.exists(p) and os.path.getsize(p)>0):
  print('download',rel,flush=True)
  with requests.get(u,stream=True,timeout=(30,300)) as r:
   r.raise_for_status(); tmp=p+'.part'
   with open(tmp,'wb') as f:
    for c in r.iter_content(1<<20):
     if c:f.write(c)
   os.replace(tmp,p)
 manifest[rel]={'url':u,'bytes':os.path.getsize(p),'sha256':sha(p)}
with open(OUT+'/structure_manifest.json','w') as f: json.dump(manifest,f,indent=2)
print(json.dumps(manifest,indent=2))
