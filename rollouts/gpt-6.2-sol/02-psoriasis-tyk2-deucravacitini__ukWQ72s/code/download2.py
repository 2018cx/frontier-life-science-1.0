import requests, concurrent.futures, json
S='https://pan-ukb-us-east-1.s3.amazonaws.com'
G='https://storage.googleapis.com'
E='https://rest.ensembl.org/vep/human/id/'
urls={
 'panidx':S+'/sumstats_flat_files/phecode-696.4-both_sexes.tsv.bgz.tbi',
 'panheader':S+'/sumstats_flat_files/phecode-696.4-both_sexes.tsv.bgz',
 'panmanifest':S+'/?list-type=2&prefix=phenotype',
 'fgld':G+'/storage/v1/b/finngen-public-data-r13/o?prefix=ld&maxResults=30',
 'fgroot':G+'/storage/v1/b/finngen-public-data-r13/o?delimiter=/&maxResults=50',
 'eurvcf':'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr19.filtered.SNV_INDEL_SV_phased_panel.vcf.gz',
 'eurpanel':'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel',
 'chip':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005527/tsoi_2012_23143594_pso_efo0000676_1_ichip.sumstats.tsv.gz',
 'lb7':'https://files.rcsb.org/ligands/download/LB7.cif',
 'drug':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/SDF',
}
for rs in ['rs12720356','rs35018800','rs2304256','rs34536443']:
 urls[rs]=E+rs+'?content-type=application/json'
def get(p):
 k,u=p
 try:
  with requests.get(u,stream=True,timeout=25,headers={'Range':'bytes=0-16383'} if k in ['panheader','eurvcf'] else {}) as r:
   print(k,r.status_code,r.headers.get('Content-Length'),r.headers.get('Content-Range'),flush=True)
   if r.ok:open('/app/analysis/'+k+'.raw','wb').write(r.content)
 except Exception as e: print(k,str(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=20) as pool:list(pool.map(get,urls.items()))
