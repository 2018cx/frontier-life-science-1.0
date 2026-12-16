import requests, concurrent.futures as c
j={
 'eh7554':'https://experimenthub.bioconductor.org/fetch/7554',
 's3EH':'https://experimenthub.s3.amazonaws.com/depmap/crispr_22Q2.rda',
 'xena_dataset':'https://gdc.xenahubs.net/download/TCGA-LUAD.mutect2_snv.tsv.gz',
 'genechr':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/EGFR?content-type=application/json',
 'gxdrive':'https://www.cbioportal.org/api/molecular-profiles/ccle_broad_2019_mutations',
 'drugKin':'https://lincs.hms.harvard.edu/db/sm/?search=osimertinib',
 'dtc':'https://drugtargetcommons.fimm.fi',
 'guidelist':'https://api.figshare.com/v2/articles/20086619',
}
def f(q):
 k,u=q
 try:
  with requests.get(u,timeout=(8,13),stream=True) as a:
   print(k,a.status_code,a.headers.get('content-length'),a.url.split('?')[0],flush=True)
   if a.ok:
    b=next(a.iter_content(65536));open('data/raw/seek_'+k,'wb').write(b);print(k,len(b),b[:35],flush=True)
 except Exception as e:print(k,repr(e),flush=True)
with c.ThreadPoolExecutor() as e:list(e.map(f,j.items()))
