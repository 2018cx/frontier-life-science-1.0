import requests,concurrent.futures
base='/pub/databases/gwas/summary_statistics/GCST90668001-GCST90669000/GCST90668010/'
emdb='/pub/emdb/structures/EMD-34705/map/emd_34705.map.gz'
urls={'gwasdir':'https://ftp.ebi.ac.uk'+base+'harmonised/', 'gwasmeta1':'https://ftp.ebi.ac.uk'+base+'GCST90668010.tsv-meta.yaml','gwasmetalt':'https://ftp.ebi.ac.uk:443'+base+'GCST90668010.tsv-meta.yaml','gwasmeta_http':'http://ftp.ebi.ac.uk'+base+'GCST90668010.tsv-meta.yaml','map_ncbi':'https://ftp.ncbi.nlm.nih.gov'+emdb,'map_ebi':'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-34705/map/emd_34705.map.gz','map_wwpdb':'https://files.wwpdb.org/pub/emdb/structures/EMD-34705/map/emd_34705.map.gz','map_ebi_alt':'https://www.ebi.ac.uk/emdb/EMD-34705?tab=download','hpa_single':'https://www.proteinatlas.org/download/rna_single_cell_type_tissue.tsv.zip','hpa_rna':'https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip','hpa_sc_normal':'https://www.proteinatlas.org/download/rna_single_cell_type.tsv.zip','aidmeta':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/9887712/assaysummary/CSV','clinvars':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&retmode=json&id='+','.join(__import__('json').load(open('/app/data/raw/clinvar2'))['esearchresult']['idlist'][:30])}
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=(8,45),stream=True); print(k,'headers',r.status_code,r.headers.get('Content-Length'),r.headers.get('content-type'),flush=True);r.raise_for_status()
  with open('/app/data/raw/'+k,'wb') as o:
   for ch in r.iter_content(512*1024):o.write(ch)
  print(k,'done',flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(16) as ex:list(ex.map(f,urls.items()))
