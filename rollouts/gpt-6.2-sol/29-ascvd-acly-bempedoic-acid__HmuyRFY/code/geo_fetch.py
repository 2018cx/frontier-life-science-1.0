import requests,concurrent.futures,re
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254952/'
v='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/'
U={'geo_supp':u+'suppl/','geo_matrix':u+'matrix/','geo_miniml':u+'miniml/','geo_gse':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254952&targ=self&form=text&view=quick','eqtl_root':v,'eqtl_cata':'https://www.ebi.ac.uk/eqtl/api/docs','eqtl_git':'https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata.tsv','ensemblcsq':'https://rest.ensembl.org/vep/human/id/rs2304496?content-type=application/json'}
def f(t):
 k,url=t
 try:
  r=requests.get(url,timeout=12);print(k,r.status_code,len(r.content),flush=True)
  if r.ok:open('data/raw/'+k,'wb').write(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,U.items()))
