from more import *
import subprocess
def probe(p):
 n,u=p
 r=subprocess.run(['curl','-sSL','--max-time','45','--retry','1','-r','0-4095','-D',n+'.head','-o',n+'.test',u],capture_output=True);print(n,r.stderr[:100],open(n+'.head').read()[-450:],flush=True)
raw={k:v.replace('harmonised/',v.split('/')[-3]+'_buildGRCh37.tsv') for k,v in urls.items()}
if __name__=='__main__':list(cf.ThreadPoolExecutor(6).map(probe,{**urls,**{k+'raw':v for k,v in raw.items()},'fin':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_I9_CHD.gz','ldref':'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr17.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'}.items()))
