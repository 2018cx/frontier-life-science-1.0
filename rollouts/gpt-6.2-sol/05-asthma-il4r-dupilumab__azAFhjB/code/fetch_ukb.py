from ranges import fetch_file
import pathlib,pysam,gzip,requests,json
base='https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/'; root=pathlib.Path('/app/data/raw'); n='phecode-495-both_sexes.tsv.bgz'; u=base+n
f=root/(n+'.tbi'); fetch_file(u+'.tbi',f,step=131072,workers=6)
urls=['https://rest.ensembl.org/map/human/GRCh38/16:26313462..28365558:1/GRCh37?content-type=application/json','https://rest.ensembl.org/map/human/GRCh38/16:27344903..27344903:1/GRCh37?content-type=application/json'];
for v in urls:
 r=requests.get(v,timeout=12);print(r.status_code,r.text[:450],flush=True)
with pysam.TabixFile(u,index=str(f)) as r,gzip.open(root/'panukb_asthma.locus.tsv.gz','wt') as o:
 print('pan-UKB',r.contigs,r.header,flush=True); h=r.header
 if not h:
  from ranges import fetch_range
  import zlib
  h=[zlib.decompressobj(31).decompress(fetch_range(u,0,131071)[0]).decode().splitlines()[0]]
 print(h,flush=True)
 for line in h: o.write(line+'\n')
 c=[s for s in ['16','chr16'] if s in r.contigs][0]; ct=0
 for a in r.fetch(c,26500000,29200000):o.write(a+'\n');ct+=1
 print('n',ct,flush=True)
