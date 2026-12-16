from geo import *
items=[('gpl.gz','https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL15nnn/GPL15572/soft/GPL15572_family.soft.gz')]
for i in ids[:3]:
 for f in re.findall('href="(GSE[^" ]+)"',open(i).read()):
  if 'SMIR' in f or 'FPKM' in f:continue
  items.append((f,'https://www.ncbi.nlm.nih.gov/geo/download/?acc='+i+'&format=file&file='+f.replace('_','%5F').replace('.','%2E')))
 for org in (['Rnor_6.0','mRatBN7.2'] if i==ids[2] else ['GRCm39']):
  f=i+'_raw_counts_'+org+'_NCBI.tsv.gz';items.append((f,'https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file='+f))
list(ThreadPoolExecutor(5).map(fetch,items))
