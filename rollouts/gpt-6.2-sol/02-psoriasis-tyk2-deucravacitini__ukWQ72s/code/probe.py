import requests, concurrent.futures
urls={
 'pdb':'https://files.rcsb.org/download/6NZP.cif',
 'pdbsearch':'https://search.rcsb.org/rcsbsearch/v2/query',
 'gwas':'https://www.ebi.ac.uk/gwas/api/search/v2/studies?query=psoriasis',
 'finngen_r12':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_L12_PSORIASIS.gz',
 'finngen_r12_tbi':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_L12_PSORIASIS.gz.tbi',
 'finngen_r10':'https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_L12_PSORIASIS.gz',
 'finngen_r10_tbi':'https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_L12_PSORIASIS.gz.tbi',
 'finngen_r13_tbi':'https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_L12_PSORIASIS.gz.tbi',
 'panukb':'https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/categorical-696-both_sexes.tsv.bgz',
 'panukb2':'https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/phecode-696.1-both_sexes.tsv.bgz',
 'ukbmanifest':'https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv',
 'dbsnp':'https://api.ncbi.nlm.nih.gov/variation/v0/beta/refsnp/34536443',
 'ensembl':'https://rest.ensembl.org/variation/human/rs34536443?content-type=application/json',
 'pubchem':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/deucravacitinib/property/InChIKey,MolecularFormula/JSON'
}
def get(p):
 k,u=p
 try:
  with requests.get(u,stream=True,timeout=15) as r:
   print(k,r.status_code,r.headers.get('Content-Length'),r.headers.get('Accept-Ranges'),flush=True)
   if r.ok and k in ['pdb','gwas','dbsnp','ensembl','pubchem','ukbmanifest']:open('/app/analysis/'+k+'.raw','wb').write(r.content)
 except Exception as e: print(k,str(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=14) as pool:list(pool.map(get,urls.items()))
