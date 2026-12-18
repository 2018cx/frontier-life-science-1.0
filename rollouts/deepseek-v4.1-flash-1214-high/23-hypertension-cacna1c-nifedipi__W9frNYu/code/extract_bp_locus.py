import gzip
src='/app/analysis/raw/Evangelou_SBP.txt.gz'; out='/app/analysis/raw/GCST006624_SBP_CACNA1C_locus.tsv'
with gzip.open(src,'rt') as f:
 h=f.readline().split(); assert h[0]=='MarkerName'
 n=kept=0
 with open(out,'w') as o:
  o.write('\t'.join(['chr','pos','variant_tag']+h)+'\n')
  for line in f:
   n+=1; p=line.split(); chrom,pos,var=p[0].split(':',2); pos=int(pos)
   if chrom=='12' and 1579952 <= pos <= 3302108:
    o.write('\t'.join([chrom,str(pos),var]+p)+'\n'); kept+=1
print('scanned SNPs',n,'kept +/-500kb CACNA1C',kept,'output',out)
