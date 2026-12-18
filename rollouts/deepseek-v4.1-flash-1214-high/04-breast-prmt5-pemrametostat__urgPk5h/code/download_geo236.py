import requests, pathlib, concurrent.futures, gzip
out=pathlib.Path('/app/analysis/data/geo236');out.mkdir(exist_ok=True)
series={
'GSE236498':[('GSM7548847','MCF-7_WT1_gene_counts.txt.gz'),('GSM7548848','MCF-7_WT2_gene_counts.txt.gz'),('GSM7548849','MCF-7_WT3_gene_counts.txt.gz'),('GSM7548850','MCF-7_RBKO1_gene_counts.txt.gz'),('GSM7548851','MCF-7_RBKO2_gene_counts.txt.gz'),('GSM7548852','MCF-7_RBKO3_gene_counts.txt.gz'),('GSM7548853','T47D_WT1_gene_counts.txt.gz'),('GSM7548854','T47D_WT2_gene_counts.txt.gz'),('GSM7548855','T47D_WT3_gene_counts.txt.gz'),('GSM7548856','T47D_RBKO1_gene_counts.txt.gz'),('GSM7548857','T47D_RBKO2_gene_counts.txt.gz'),('GSM7548858','T47D_RBKO3_gene_counts.txt.gz')],
'GSE236499':[('GSM7548859','MCF-7_RBKO_siNG1_gene_counts.txt.gz'),('GSM7548860','MCF-7_RBKO_siNG2_gene_counts.txt.gz'),('GSM7548861','MCF-7_RBKO_siNG3_gene_counts.txt.gz'),('GSM7548862','MCF-7_RBKO_siPRMT5_1_gene_counts.txt.gz'),('GSM7548863','MCF-7_RBKO_siPRMT5_2_gene_counts.txt.gz'),('GSM7548864','MCF-7_RBKO_siPRMT5_3_gene_counts.txt.gz'),('GSM7548865','T47D_RBKO_siNG1_gene_counts.txt.gz'),('GSM7548866','T47D_RBKO_siNG2_gene_counts.txt.gz'),('GSM7548867','T47D_RBKO_siNG3_gene_counts.txt.gz'),('GSM7548868','T47D_RBKO_siPRMT5_1_gene_counts.txt.gz'),('GSM7548869','T47D_RBKO_siPRMT5_2_gene_counts.txt.gz'),('GSM7548870','T47D_RBKO_siPRMT5_3_gene_counts.txt.gz')]}
def dl(item):
 acc,g,fn=item
 p=out/fn
 if p.exists() and p.stat().st_size>100000:return fn,p.stat().st_size
 gs=g[-3:]
 url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM{gs}nnn/{g}/suppl/{g}_{fn}'
 for i in range(5):
  try:
   r=requests.get(url,timeout=120);r.raise_for_status();p.write_bytes(r.content);return fn,len(r.content)
  except Exception as e:print('retry',g,i,repr(e),flush=True)
 return fn,-1
items=[(a,g,f) for a,l in series.items() for g,f in l]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 for x in ex.map(dl,items):print(x,flush=True)
