import requests,concurrent.futures
base='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/'
g='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006862/harmonised/29273806-GCST006862-EFO_0000270.h.tsv.gz'
urls={'TAGC':g,'TAGC new':g+'?rangecheck=1','lung':base+'sumstats/QTS000015/QTD000271/QTD000271.all.tsv.gz.tbi','Th2':base+'sumstats/QTS000026/QTD000454/QTD000454.all.tsv.gz.tbi','parquet':base+'r8/sumstats/QTS000015/QTD000271/QTD000271.all.parquet','GTEx API':'https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=ENSG00000077238.14&tissueSiteDetailId=Lung&datasetId=gtex_v8','GTEx data':'https://storage.googleapis.com/gtex-resources/GTEx_Analysis_v8_QTLs/GTEx_Analysis_v8_eQTL_all_associations/Lung.allpairs.txt.gz','fingen':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_J10_ASTHMA.gz.tbi','finn data':'https://storage.googleapis.com/storage/v1/b/finngen-public-data-r12/o?prefix=summary_stats&maxResults=3'}
def get(x):
 k,v=x
 try:
  with requests.get(v,headers={'Range':'bytes=0-65535'} if k not in ('GTEx API','finn data') else {},timeout=12,stream=True) as r:
   s=next(r.iter_content(600));print(k,r.status_code,{k:v for k,v in r.headers.items() if k.lower() in ['content-length','content-range','accept-ranges']},s[:160],flush=True)
 except Exception as e: print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(8) as p: list(p.map(get,urls.items()))
