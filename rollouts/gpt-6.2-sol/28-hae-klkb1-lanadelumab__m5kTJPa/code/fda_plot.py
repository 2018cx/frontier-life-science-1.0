'''Digitize the embedded measurement figure (not its accompanying interpretation).'''
from pathlib import Path
import numpy as np
import pymupdf
from PIL import Image
import csv
from io import BytesIO
p=Path('analysis/raw/FDA_MultidisciplineR.pdf')
with pymupdf.open(p) as doc:
 xref=doc[66].get_images()[0][0] # Figure 9, PDF page 67
 pix=pymupdf.Pixmap(doc,xref); pix.save('analysis/figures/fda_fig9_original.png')
 im=np.asarray(Image.open(BytesIO(pix.tobytes('png'))).convert('RGB'))
cols=[((42,37,217),'Placebo'),((178,24,43),'150 mg Q4W'),((1,102,94),'300 mg Q4W'),((84,48,5),'300 mg Q2W')]
# Axis labels 200,100,0 at corresponding tick-centered rows 17,101,184.
Y=np.polyfit([17,101,184],[200,100,0],1); print('calibration',Y)
# Determine bar edges from exact interior fill colours. Do not digitize SD bars.
with open('analysis/tables/fda_fig9_digitized.tsv','w') as f:
 out=csv.writer(f,delimiter='\t');out.writerow(['day','arm','bar_edge_pixel','approx_mean_percent_change_from_baseline']);
 for j,day in enumerate([56,98,140,182]):
  for n,(rgb,arm) in enumerate(cols):
   mid=[113,145,176,208][n]+140*j; z=np.all(im[7:267,mid-6:mid+7]==rgb,axis=2).sum(axis=1); yy=np.where(z>=10)[0]+7
   edge=int(yy.min() if yy.max()<184 else yy.max()); value=round(np.polyval(Y,edge),1);out.writerow([day,arm,edge,value]);print(day,arm,edge,value)
