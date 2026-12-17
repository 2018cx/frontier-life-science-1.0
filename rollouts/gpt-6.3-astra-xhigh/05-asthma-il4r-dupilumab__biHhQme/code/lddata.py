from meta import base
import requests,gzip,io,zlib,sys,subprocess
from pathlib import Path
u='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz'
args=[str(base/'kg16.tbi'),u,'chr16','27090000','27590000']
# Reuse virtual offsets with VCF positions. Keep header independently.
code=open('remote_tabix.py').read().replace('p=int(f[2])','p=int(f[1])').replace('f[1]==chrom','f[0]==chrom').replace("int(x.split('\\t')[2])","int(x.split('\\t')[1])");sys.argv[1:]=args
for i in range(4):
 try:
  raw=requests.get(u,headers={'Range':'bytes=0-200000'},timeout=30).content;hdr=next(x for x in gzip.GzipFile(fileobj=io.BytesIO(raw)) if x.startswith(b'#CHROM'));print('samples',len(hdr.split(b'\t'))-9,file=sys.stderr);(base/'kgheader').write_bytes(hdr);break
 except Exception as e:print(e,file=sys.stderr)
exec(code)
