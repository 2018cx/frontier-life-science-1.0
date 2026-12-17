from fetch import raw
import requests,pysam,zlib
for ph in ['icd10-J45-both_sexes','categorical-20002-both_sexes-1111']:
 u='https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/'+ph+'.tsv.bgz'
 with pysam.TabixFile(u,index=u+'.tbi') as t:
  with open('tables/'+ph+'.tsv','w') as h:
   for x in t.fetch('16',26900000,27800000):print(x,file=h)
 r=requests.get(u,headers={'Range':'bytes=0-65535'});(raw/(ph+'.header')).write_bytes(zlib.decompress(r.content,31).splitlines()[0])
