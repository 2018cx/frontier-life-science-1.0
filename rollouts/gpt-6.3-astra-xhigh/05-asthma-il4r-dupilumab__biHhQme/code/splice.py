from moreqtl import *
from regional import abf,coloc,K,gene
for n in [275,360]:
 d='QTD%06d'%n;u=f'ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/{d}/{d}';idx=base/(d+'.cc.tbi');out='tables/'+d+'.cc.tsv'
 if not grab(u+'.cc.tsv.gz.tbi',idx,valid):continue
 with open(out,'w') as o:subprocess.run(['python','remote_tabix.py',str(idx),'http://'+u+'.cc.tsv.gz','16','27090000','27590000'],stdout=o,check=True)
