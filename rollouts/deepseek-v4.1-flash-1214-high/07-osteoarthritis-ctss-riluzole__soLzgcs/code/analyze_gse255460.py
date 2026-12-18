import pandas as pd,gzip,argparse,numpy as np,os
from scipy import stats
D='/app/data/geo/'
# read metadata 1.9MB, cell types, sample IDs
m=pd.read_csv(D+'GSE255460_metadata.csv.gz')
print('cells',len(m),'samples',m['sample'].nunique(),'groups',m.groupby('sample').first().groupby('group').size().to_dict(),'traits',m.groupby('sample').first().trait.value_counts().to_dict())
print('celltypes',m.celltype.value_counts().to_dict())
# Parse streamed tar gz without decompress entire archive? tar is gz compressed so must stream; search each member and read whole file into line processing.
print('tar member listing streaming extraction of CTSS rows:')
# Because tar is random order and gzip stream can't seek, stream all once and write CTSS row(s). Download ended incomplete 47MB; stop if corrupt.
with gzip.open(D+'GSE255460_sc_counts.txt.tar.gz','rb') as gz:
 import tarfile
 try:
  tf=tarfile.open(fileobj=gz,mode='r|')
  for mem in tf:
   print('member',mem.name,mem.size)
   if mem.isfile():
    f=tf.extractfile(mem)
    # line format? scan first and CTSS
    first=f.readline().decode(errors='ignore'); print('header',first[:300])
    ctss=None
    for line in f:
     if line.startswith(b'CTSS\t') or line.startswith(b'CTSS '):
      ctss=line;break
    print('CTSS found',ctss is not None, len(ctss) if ctss else None)
    if ctss: open('/app/analysis/out/'+os.path.basename(mem.name)+'.CTSS.txt','wb').write(first.encode()+ctss)
 except Exception as e:
  print('STREAM_ERROR',repr(e))
