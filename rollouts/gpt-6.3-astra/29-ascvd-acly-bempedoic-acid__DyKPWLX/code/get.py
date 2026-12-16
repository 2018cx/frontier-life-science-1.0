import requests,concurrent.futures as cf,os
os.chdir('/app/analysis')
def get(pair):
 n,u=pair
 try:
  if os.path.exists(n):return
  with requests.get(u,stream=True,timeout=70) as r:
   print(n,r.status_code,r.headers.get('content-length'),flush=True)
   if r.ok:
    with open(n+'.part','wb') as f:
     for b in r.iter_content(262144):f.write(b)
    os.rename(n+'.part',n)
 except Exception as e:print(n,e)
def run(d):list(cf.ThreadPoolExecutor(9).map(get,d.items()))
if __name__=='__main__':
 ids=[i['id'] for i in requests.get('https://rest.uniprot.org/uniprotkb/P53396.json').json()['uniProtKBCrossReferences'] if i['database']=='PDB']
 run({'tissue.zip':'https://www.proteinatlas.org/download/rna_tissue_gtex.tsv.zip','med.gct.gz':'https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz','ba.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/bempedoic%20acid/SDF','coa.sdf':'https://files.rcsb.org/ligands/download/COA_ideal.sdf','lip':'https://csg.sph.umich.edu/willer/public/lipids2021/','cad':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/','ldl':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90239001-GCST90240000/GCST90239658/',**{i+'.cif':'https://files.rcsb.org/download/'+i+'.cif' for i in ids}})
