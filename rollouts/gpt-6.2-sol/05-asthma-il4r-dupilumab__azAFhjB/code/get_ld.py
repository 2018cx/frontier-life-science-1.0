import requests,pysam,pathlib,concurrent.futures
from ranges import fetch_file
from eqtl_region import chunks
P=pathlib.Path('/app/data/raw'); B='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/'; name='CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz'
urls=[B+name+'.tbi',B+'20130606_g1k_3202_samples_ped_population.txt','https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel']
def f(v):
 r=requests.get(v,timeout=16);print(v,r.status_code,len(r.content),flush=True)
 if r.ok:(P/v.rsplit('/',1)[1]).write_bytes(r.content)
with concurrent.futures.ThreadPoolExecutor(3) as p:list(p.map(f,urls))
with pysam.VariantFile(B+name,index_filename=str(P/(name+'.tbi'))) as f:
 print('VCF contigs',list(f.header.contigs)[:20], 'n samples', len(f.header.samples),flush=True)
 with pysam.VariantFile(str(P/'ref16.vcf.gz'),'wz',header=f.header) as out:
  for row in f.fetch('chr16',26913461,27765558):out.write(row)
