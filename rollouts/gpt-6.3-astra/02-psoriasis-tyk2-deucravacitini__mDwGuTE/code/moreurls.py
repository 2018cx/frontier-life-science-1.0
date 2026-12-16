from fetch import run
u='https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/'
d={n:u+n+'.tsv.bgz' for n in ['phecode-696.4-both_sexes','icd10-L40-both_sexes','categorical-20002-both_sexes-1453']}
d.update({r:'https://rest.ensembl.org/vep/human/id/'+r+'?content-type=application/json' for r in ['rs12720356','rs2304256','rs35018800','rs280519','rs12720270','rs74956615']})
d['vcf']='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr19.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
d['s3']='https://pan-ukb-us-east-1.s3.amazonaws.com/?prefix=sumstats_flat_files/phecode-696'
d['fg']='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_L12_PSORIASIS.gz'
