#!/usr/bin/env python3
"""Digitize the Cav1.2 nifedipine dose-response in thesis Figure 3.2C and refit it.
The source is a public CC BY-NC-SA thesis figure, not raw patch-clamp traces."""
import numpy as np,json
from scipy import optimize
from PIL import Image,ImageDraw
# Pixel centers found by connected-component analysis of dark circular markers.
x=np.array([174.0,213.0,229.0,267.5,284.0,339.0,394.5]); y=np.array([664.5,627.5,618.5,521.5,504.0,474.0,466.0])
# Axis calibration from visible tick/axis pixels.
xt=np.array([119.25,174.5,229.75,285.5,341.0,396.25,451.25]); xl=np.array([-1,0,1,2,3,4,5],float)
a_x,b_x=np.polyfit(xt,xl,1); y0,y1=690.0,444.0
logc=a_x*x+b_x; c=10**logc; block=(y0-y)/(y0-y1)
print('x-axis log10(nM) calibration',a_x,b_x,'R2',1-((xl-(a_x*xt+b_x))**2).sum()/((xl-xl.mean())**2).sum())
print('digitized points')
for xx,yy,cc,bb in zip(x,y,c,block): print(xx,yy,cc,bb)
def model(c,ic50,hill,maxblock): return maxblock*c**hill/(ic50**hill+c**hill)
popt,pcov=optimize.curve_fit(model,c,block,p0=[20,1,0.9],bounds=([0.1,0.1,0.5],[1e5,5,1]))
se=np.sqrt(np.diag(pcov)); print('fit IC50 nM',popt[0],'SE_fit',se[0],'Hill',popt[1],'max',popt[2])
pred=model(c,*popt); print('residuals',block-pred,'RMSE',np.sqrt(np.mean((block-pred)**2)))
# Pixel perturbation sensitivity: marker centers +/-1 px in both axes.
rng=np.random.default_rng(11); fits=[]
for _ in range(4000):
 xx=x+rng.uniform(-1,1,len(x)); yy=y+rng.uniform(-1,1,len(y)); cc=10**(a_x*xx+b_x); bb=(y0-yy)/(y0-y1)
 try:
  q,_=optimize.curve_fit(model,cc,bb,p0=popt,bounds=([0.1,0.1,0.5],[1e5,5,1])); fits.append(q)
 except Exception: pass
fits=np.array(fits); print('pixel-bootstrap IC50 95%',np.quantile(fits[:,0],[.025,.5,.975]),'Hill 95%',np.quantile(fits[:,1],[.025,.5,.975]),'max 95%',np.quantile(fits[:,2],[.025,.5,.975]))
# Diagnostic overlay
im=Image.open('/app/analysis/data/thesis_fig3_2_image0_Image851.jpg.png').convert('RGB'); d=ImageDraw.Draw(im)
for xx,yy in zip(x,y): d.ellipse((xx-9,yy-9,xx+9,yy+9),outline=(255,0,0),width=2)
im.crop((90,410,470,710)).resize((1520,1200)).save('/app/analysis/data/thesis_fig3_2_panelC_digitized_overlay.png')
json.dump({'points':[{'x_px':float(a),'y_px':float(b),'concentration_nM':float(c0),'fraction_blocked':float(b0)} for a,b,c0,b0 in zip(x,y,c,block)],'fit':{'IC50_nM':float(popt[0]),'hill':float(popt[1]),'max_block':float(popt[2]),'rmse':float(np.sqrt(np.mean((block-pred)**2)))},'pixel_bootstrap':{'IC50_ci':np.quantile(fits[:,0],[.025,.5,.975]).tolist(),'hill_ci':np.quantile(fits[:,1],[.025,.5,.975]).tolist(),'max_ci':np.quantile(fits[:,2],[.025,.5,.975]).tolist()}},open('/app/analysis/results/thesis_cav12_nifedipine_digitized_fit.json','w'),indent=1)
