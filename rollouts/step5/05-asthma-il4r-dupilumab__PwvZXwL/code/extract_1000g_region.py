import gzip,json,subprocess,zlib
from pathlib import Path
from tabix_region_extract import parse_tbi,virtual_parts
base='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/'
name='ALL.chr16.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
url=base+name
index='/app/data/tabix/1000G_chr16.vcf.gz.tbi'
subprocess.run(['curl','--http1.1','--retry','10','--retry-all-errors','-fsSL',url+'.tbi','-o',index],check=True)
refs,summary=parse_tbi(index)
ref=next(r for r in refs if r['name']=='16')
start,end=26300000,28300000
linear=ref['linear']
sv=next((v for v in linear[start>>14:] if v),0)
ev=next((v for v in linear[min((end>>14)+1,len(linear)):] if v),None)
if ev is None:ev=max(e for _,e in ref['chunks'])
sc,su=virtual_parts(sv);ec,eu=virtual_parts(ev)
partial='/app/data/1000G_chr16_region.partial.vcf.gz'
subprocess.run(['curl','--http1.1','--retry','12','--retry-all-errors','-fsSL','-r',f'{sc}-{ec-1}',url,'-o',partial],check=True)
header=subprocess.run(['curl','--http1.1','--retry','12','--retry-all-errors','-fsSL','-r','0-1048575',url],stdout=subprocess.PIPE,check=True).stdout
text=zlib.decompressobj(16+zlib.MAX_WBITS).decompress(header).decode()
header_lines=[line for line in text.splitlines() if line.startswith('#')]
if not any(line.startswith('#CHROM') for line in header_lines):
 raise RuntimeError('Incomplete VCF header')
with gzip.open(partial,'rt') as inp,open('/app/data/1000G_chr16_region.vcf','w') as out:
 for line in header_lines: out.write(line+'\n')
 first=True
 for line in inp:
  if first:
   first=False
   continue
  if line.startswith('#'):
   continue
  fields=line.rstrip('\n').split('\t')
  if len(fields)<2: continue
  pos=int(fields[1])
  if start<=pos<=end:out.write(line)
summary.update({'url':url,'start':start,'end':end,'start_virtual':sv,'end_virtual':ev,'range':f'{sc}-{ec-1}','compressed_bytes':ec-sc,'header_lines_in_partial':len(header_lines)})
json.dump(summary,open('/app/analysis/1000g_extraction_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2))
