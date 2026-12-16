from concurrent.futures import ThreadPoolExecutor
import urllib.request as u,os,importlib.util
print([x for x in ['numpy','scipy','Bio','pandas','gemmi'] if importlib.util.find_spec(x)])
def fetch(item):
 k,url=item
 try:
  if not os.path.exists(k):
   d=u.urlopen(url,timeout=18).read();open(k,'wb').write(d)
  print(k,os.stat(k).st_size,flush=True)
 except Exception as e: print(k,e)
urls={i+'.pdb':'https://files.rcsb.org/download/'+i+'.pdb' for i in ['1EQG','4PH9','1DIY','3HS5','3HS6','5KIR','6Y3C']}
urls.update({i+'.fa':'https://rest.uniprot.org/uniprotkb/'+i+'.fasta' for i in ['P23219','P35354']})
urls.update({'tissue.zip':'https://www.proteinatlas.org/download/rna_tissue_consensus.tsv.zip','brain.zip':'https://www.proteinatlas.org/download/rna_brain_gtex.tsv.zip','sc.zip':'https://www.proteinatlas.org/download/rna_single_cell_type.tsv.zip','geo':'https://www.ncbi.nlm.nih.gov/gds/?term=hypothalamus+LPS','geo2':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=inflammatory+pain','IBP.cif':'https://files.rcsb.org/ligands/download/IBP.cif','gtex.gz':'https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz'})
if __name__=='__main__':
 list(ThreadPoolExecutor(14).map(fetch,urls.items()))
 for f in sorted(os.listdir()):
  if f.endswith('.pdb'): print(f,*[l.strip() for l in open(f) if l.startswith(('HETNAM','SOURCE   2','REMARK   2 RESOLUTION','DBREF '))][:16])
  if f.endswith('.zip'):
   import zipfile
   z=zipfile.ZipFile(f);print(z.open(z.namelist()[0]).read(220))
