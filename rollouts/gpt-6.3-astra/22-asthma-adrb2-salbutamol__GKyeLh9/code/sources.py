from fetch import urls
from more import extra
from extra import u
import hashlib
sources={**urls,**extra,**u,'density.gz':'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-30681/map/emd_30681.map.gz','full.gz':u['gene.gz']}
for k in '7DHI.pdb 7DHR.pdb 3SN6.pdb 2RH1.pdb beta1 beta2 68H.sdf sal.sdf synonyms density.gz allcounts.tsv.gz full.gz r3.gz r3meta.gz spirometry asthma protocol mcqdoc spirometryE.htm spirometryG.htm asthmaE.htm asthmaG.htm spirometryE.xpt spirometryG.xpt asthmaE.xpt asthmaG.xpt'.split():print(k,hashlib.sha256(open(k,'rb').read()).hexdigest(),sources[k],sep='\t')
