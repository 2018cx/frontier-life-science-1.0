from pathlib import Path
import csv
import numpy as np
from scipy.optimize import curve_fit
import pymupdf
from PIL import Image,ImageDraw
P=Path('/app/data/raw'); O=Path('/app/analysis')
# Manual marker-center digitization of the deposited PDF, verified against the raster.
# Coordinates refer to render at 1.8x, cropped at (110,140,1000,1120).
entries=[
 ('S1d_WT',1,294,420,48,475,380,60,[(3,302,468),(6,310,460),(12,325,435),(24,357,399),(48,420,394)]),
 ('S1d_V122I',1,294,420,48,475,380,60,[(3,302,435),(6,310,403),(12,325,392),(24,357,392),(48,420,392)]),
 ('S2d_V122I_DMSO',2,522,769,50,957,797,60,[(48,759,832)]),
 ('S2d_V122I_tafamidis',2,522,769,50,957,797,60,[(48,759,956)])]
def pdf(id):return pymupdf.open(next((P/f'dep_{id}_4_files').glob('*.pdf')))
d=pdf('2042454')
def render(d,i):
 p=d[i].get_pixmap(matrix=pymupdf.Matrix(1.8,1.8)); return Image.frombytes('RGB',[p.width,p.height],p.samples).crop((110,140,1000,1120))
images={i:render(d,i) for i in (1,2)}
with open(O/'tables'/'raster_exchange.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['series','time_h','x_pixel','y_pixel','mixed_band_percent']);
 for label,page,x0,x1,tmax,y0,y1,ymax,pts in entries:
  fac=ymax/(y0-y1); vals=[]; a,b=pts[-1][1:]; draw=ImageDraw.Draw(images[page]);
  for t,x,y in pts:
   assert abs(t-(x-x0)*tmax/(x1-x0))<0.6; val=fac*(y0-y);vals.append(val);w.writerow([label,t,x,y,val]);draw.line((x-5,y,x+5,y),fill='red');draw.line((x,y-5,x,y+5),fill='red')
  print(label,'mixed band % (approx)',np.round(vals,1),'±3 pixel calibration = ±',round(3*fac,1),'pp');
  if len(vals)>1:
   ts=np.array([p[0] for p in pts]); k=curve_fit(lambda t,k:52*(1-np.exp(-k*t)),ts,vals,bounds=(0,np.inf))[0][0];print(label,'descriptive apparent exchange rate, shared 52% plateau, h-1',round(k,3));
for i,im in images.items(): im.save(O/'figures'/f'raster_exchange_digitized_{i+1}.png')
# Oxidation supplement panel b: solid squares are unmodified WT, circles oxi-WT,
# triangles car-WT. Read the high and low markers at day 21 conservatively;
# overlapping marker shapes are not used for reagent-specific estimates.
d=pdf('2432788'); im=render(d,2); g=ImageDraw.Draw(im); x=729
for y in (492,501):g.line((x-6,y,x+6,y),fill='red'); g.line((x,y-6,x,y+6),fill='red')
im.save(O/'figures'/'oxidation_digitized.png')
print('WT acid aggregation, day 21 insoluble TTR markers approximate range percent', [(604-y)*80/(604-448) for y in (501,492)])
