import requests,concurrent.futures,sys
U={
'ldl':'https://gwas.mrcieu.ac.uk/files/ieu-b-110/ieu-b-110.vcf.gz.tbi',
'cad':'https://gwas.mrcieu.ac.uk/files/ieu-b-39/ieu-b-39.vcf.gz.tbi',
'cadold':'https://gwas.mrcieu.ac.uk/files/ieu-a-7/ieu-a-7.vcf.gz.tbi',
'fin':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_I9_CORATHER.gz.tbi',
'fin2':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_I9_CHD.gz.tbi',
'fin3':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_I9_CAD.gz.tbi',
'glgc':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002412/',
'catalog':'https://www.ebi.ac.uk/gwas/api/search/studies/GCST90002412',
'gtexapi':'https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=ENSG00000131473.17&datasetId=gtex_v8',
'hpa':'https://www.proteinatlas.org/download/rna_tissue_consensus.tsv.zip',
'hpagtex':'https://www.proteinatlas.org/download/rna_tissue_gtex.tsv.zip',
'hpaprot':'https://www.proteinatlas.org/download/normal_tissue.tsv.zip',
'acly':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/ACLY?content-type=application/json',
'acsvl':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/SLC27A2?content-type=application/json',
'pdb':'https://files.rcsb.org/download/6POF.cif',
'uni':'https://rest.uniprot.org/uniprotkb/P53396.json',
'leg':'https://api.opengwas.io/files/ieu-b-110/ieu-b-110.vcf.gz.tbi',
'geo':'https://ftp.ncbi.nlm.nih.gov/geo/',
'kg':'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr17.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz.tbi',
}
def f(pair):
 k,u=pair
 try:
  r=requests.get(u,timeout=15,stream=True); print(k,r.status_code,r.headers.get('content-length'),r.url,flush=True)
  if r.ok and k not in {'geo','glgc'}:
   open('data/raw/'+k,'wb').write(r.content)
 except Exception as e: print(k,str(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(20) as ex:list(ex.map(f,U.items()))
