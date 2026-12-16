import sys,pathlib;sys.path.insert(0,'/app/analysis');import pysam_proxy
spec=[('GCST90319906','GCST90319001-GCST90320000'),('GCST90399701','GCST90399001-GCST90400000')]
for acc,g in spec:
 u=f'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{g}/{acc}/harmonised/{acc}.h.tsv.gz'
 lines=pysam_proxy.fetch(u,f'/app/data/raw/{acc}.h.tsv.gz.tbi','2:31330000-31420000')
 open(f'/app/data/raw/{acc}_XDH_cis.tsv','w').write('\n'.join(lines)+'\n');print(acc,len(lines))
