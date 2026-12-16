import requests,concurrent.futures,os,subprocess,sys
import pysam
base='https://storage.googleapis.com/finngen-public-data-r12/'
nih='https://ftp.ncbi.nlm.nih.gov/1000genomes/ftp/release/20130502/'
vcf='ALL.chr17.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz'
U={k:(base+f'summary_stats/release/finngen_R12_{k}.gz','17',40_800_000,42_950_000) for k in ['I9_CORATHER','I9_CHD']}
U['refLD']=(nih+vcf,'17',39_000_000,41_100_000)
def f(t):
 k,(u,chrom,lo,hi)=t
 try:
  path=f'analysis/tables/{k}.slice'
  src=pysam.TabixFile(u); n=0
  with open(path,'w') as out:
   for row in src.header:out.write(row+'\n')
   for row in src.fetch(chrom,lo-1,hi):out.write(row+'\n');n+=1
  print(k,n,flush=True)
 except Exception as e:print(k,type(e).__name__,str(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(6) as ex:list(ex.map(f,U.items()))
