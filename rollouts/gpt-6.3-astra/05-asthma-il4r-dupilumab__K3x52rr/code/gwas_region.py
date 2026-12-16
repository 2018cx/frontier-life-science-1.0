import pysam,csv,math,json
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90476001-GCST90477000/GCST90476024/harmonised/GCST90476024.h.tsv.gz'
f=pysam.TabixFile(u)
rows=[next(csv.reader([x],delimiter='\t')) for x in f.fetch('16',27313461,27365558)]
print('IL4R_GRCh38_variants',len(rows))
rows.sort(key=lambda r: float(r[7]) if r[7]!='NA' else 1)
print('min_p_row',rows[0])
for r in rows:
 if r[8]=='rs1801275': print('rs1801275',r)
