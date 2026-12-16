import requests,concurrent.futures
from pathlib import Path
b='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
urls={'hermes_dir':b+'GCST90728001-GCST90729000/GCST90728698/harmonised/','hermes_api':'https://www.ebi.ac.uk/gwas/summary-statistics/api/studies/GCST90728698/chromosomes/16/associations?start=31300000&end=31600000','gwas_eur_dir':b+'GCST90475001-GCST90476000/GCST90475983/harmonised/','clinvarfrg':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&id=4857262,4879630,5038167&rettype=vcv&retmode=xml','pubchem_aid2061287':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/2061287/CSV','zenodo':'https://zenodo.org/api/records?q=dapagliflozin%20AND%20SGLT1&size=15','dryad':'https://datadryad.org/api/v2/search?q=dapagliflozin','googlepat':'http://patents.google.com/patent/US20250129055A1/en','lens':'https://patentimages.storage.googleapis.com/pdfs/US6515117.pdf','kidneyqtlmeta':'https://www.ebi.ac.uk/eqtl/api/v2/datasets?size=500','rs28767806':'https://rest.ensembl.org/vep/human/id/rs28767806?content-type=application/json','pdbj_map':'https://files.wwpdb.org/pub/emdb/structures/EMD-34705/other/'}
def f(kv):
 k,v=kv
 try:
  r=requests.get(v,timeout=12); print(k,r.status_code,len(r.content),r.headers.get('Content-Type'),flush=True); r.raise_for_status();Path('/app/data/raw',k).write_bytes(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(15) as ex:list(ex.map(f,urls.items()))
