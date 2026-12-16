import requests,concurrent.futures
base='https://pan-ukb-us-east-1.s3.amazonaws.com/'
g='https://storage.googleapis.com/ukbb-gwas-public/round2/'
urls=[base+'sumstats_flat_files/categorical-6152-both_sexes-8.tsv.bgz.tbi',base+'sumstats_flat_files/phecode-495-both_sexes.tsv.bgz.tbi',base+'sumstats_flat_files/phecode-495-both_sexes.tsv.bgz',base+'sumstats_flat_files/categorical-6152-both_sexes-8.tsv.bgz',base+'sumstats_flat_files/phenotype_manifest.tsv.bgz',g+'additive-tsvs/22127.gwas.imputed_v3.both_sexes.tsv.bgz',g+'additive-tsvs/6152_8.gwas.imputed_v3.both_sexes.tsv.bgz',g+'additive-tsvs/6152_8.gwas.imputed_v3.both_sexes.tsv.bgz.tbi']
def f(u):
 try:
  r=requests.get(u,headers={'Range':'bytes=0-8191'},timeout=12);print(r.status_code,u,r.headers.get('Content-Range'),r.content[:10],flush=True)
 except Exception as e:print(u,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(8) as e:list(e.map(f,urls))
