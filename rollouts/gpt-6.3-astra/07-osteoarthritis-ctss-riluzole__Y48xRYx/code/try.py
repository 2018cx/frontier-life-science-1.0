from fetch import *
import re
d={}
for i in [57218,114007,104782,152805,169454,220243,117999,98918,168505,114007,129147,113825]:
 if i in [57218,117999,98918,168505,129147,113825]:d[str(i)+'series.gz']=geo(i,f'matrix/GSE{i}_series_matrix.txt.gz')
 if not os.path.exists(str(i)):continue
 for f in re.findall('href="(GSE[^" ]+)"',open(str(i)).read()):
  if 'xlsx' in f or 'OA_normal' in f or i in [152805,57218]:
   d['web'+f]=f'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE{i}&format=file&file='+f
   d['ftp'+f]=geo(i)+f
batch(d)
