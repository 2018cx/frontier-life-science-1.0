from geo import *
items=[('platform','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL15572&targ=self&form=text&view=full'),('annot.gz','https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL15nnn/GPL15572/annot/GPL15572.annot.gz'),('rat.gz','https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Rattus_norvegicus.gene_info.gz')]
for i in [ids[0],ids[2]]:
 for f in re.findall('href="(GSE[^" ]+)"',open(i).read()):
  if 'SMIR' in f or 'FPKM' in f:continue
  items.append((f,'https://www.ncbi.nlm.nih.gov/geo/download/?acc='+i+'&format=file&file='+f))
list(ThreadPoolExecutor(6).map(fetch,items))
