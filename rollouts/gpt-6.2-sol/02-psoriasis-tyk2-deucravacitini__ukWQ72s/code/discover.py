import requests, concurrent.futures
P='https://www.ebi.ac.uk/gwas'
S='https://pan-ukb-us-east-1.s3.amazonaws.com'
urls={
 'fg13':'https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_L12_PSORIASIS.gz',
 'fg13idx':'https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_L12_PSORIASIS.gz.tbi',
 'pan':'https://pan.ukbb.broadinstitute.org/docs/downloads',
 'bucket':S+'/?list-type=2&max-keys=40',
 'bucket2':S+'/?list-type=2&prefix=sumstats_flat_files/phecode-696',
 'ebi1':P+'/rest/api/efoTraits/EFO_0000676/studies?size=100',
 'ebi2':P+'/api/search/v2/studies?q=psoriasis',
 'ebi3':P+'/rest/api/studies/GCST005527',
 'ebi4':P+'/api/study/v2/studies/GCST005527',
 'ebi5':P+'/api/search/v2/studies?query=EFO_0000676',
 'nhgri':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005527/',
 'pdb221':'https://files.rcsb.org/download/6NZP-sf.cif',
 'pdbval':'https://files.rcsb.org/pub/pdb/validation_reports/nz/6nzp/6nzp_validation.xml.gz',
 'vep':'https://rest.ensembl.org/vep/human/id/rs34536443?content-type=application/json',
 'tyk2':'https://rest.uniprot.org/uniprotkb/P29597.fasta',
 'jak1':'https://rest.uniprot.org/uniprotkb/P23458.fasta',
 'jak2':'https://rest.uniprot.org/uniprotkb/O60674.fasta',
 'jak3':'https://rest.uniprot.org/uniprotkb/P52333.fasta',
}
def get(p):
 k,u=p
 try:
  with requests.get(u,stream=True,timeout=12,headers={'Range':'bytes=0-16383'} if k=='fg13' else {}) as r:
   print(k,r.status_code,r.headers.get('Content-Length'),r.headers.get('Content-Range'),flush=True)
   if r.ok:open('/app/analysis/'+k+'.raw','wb').write(r.content)
 except Exception as e: print(k,str(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=20) as pool:list(pool.map(get,urls.items()))
