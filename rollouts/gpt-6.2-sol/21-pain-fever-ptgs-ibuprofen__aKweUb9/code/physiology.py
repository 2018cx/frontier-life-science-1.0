from pathlib import Path
from itertools import combinations
import io
import numpy as np
import openpyxl
import pymupdf as pdf
from PIL import Image
from scipy.stats import t
ROOT=Path('/app'); R=ROOT/'data/raw'

def estimate(trt,ctl):
    a=np.array(trt); b=np.array(ctl); d=a.mean()-b.mean(); va=a.var(ddof=1)/len(a);vb=b.var(ddof=1)/len(b); df=(va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1)); h=t.ppf(.975,df)*np.sqrt(va+vb)
    vals=np.r_[a,b]; c=np.array(list(combinations(range(len(vals)),len(a)))); total=vals.sum(); sums=vals[c].sum(axis=1); p=np.mean(np.abs(sums/len(a)-(total-sums)/len(b))>=abs(d)-1e-12)
    return f'n={len(a)}/{len(b)} means {a.mean():.3f}/{b.mean():.3f} diff={d:.3f} CI95 [{d-h:.3f},{d+h:.3f}] permutation p={p:.4f}'

w=openpyxl.load_workbook(R/'fever-pge2.xlsx',data_only=True); rows=list(w['Fig1C'].values); time=np.array(rows[1][2:]);
for block in (rows[2:14],rows[14:26]):
    print('Fever',block[0][0]); ctl=[]; trt=[]
    for _,lbl,*v in block:
        assert ('Saline' in lbl)^('PGE2' in lbl)
        (ctl if 'Saline' in lbl else trt).append(v)
    for label,mask in [('pre -5 to -1',(time>=-5)&(time<0)),('post 1 to 20',time>0),('post 5 to 15',(time>=5)&(time<=15)),('at 20',time==20)]:
        print(label,estimate(np.array(trt)[:,mask].mean(axis=1),np.array(ctl)[:,mask].mean(axis=1)))

p=pdf.open(R/'pain-figures.pdf'); im=Image.open(io.BytesIO(p.extract_image(p[2].get_images(full=True)[0][0])['image'])).convert('L'); a=np.asarray(im)
print('Pain Fig 1C raster size:',im.size)
# Calibrate against four one-unit tick intervals. For each mean bar, find the
# horizontal segment with the largest number of dark pixels in its neighborhood.
ticks=np.array([1353,1202,1050,898,747]); slope,intercept=np.polyfit(ticks,np.arange(5),1)
print('Pain calibration y pixels',ticks,'slope',round(slope,6),'intercept',round(intercept,5))
for name,(x0,x1,y0,y1) in {'Buffer':(780,910,1199,1220),'PGE2':(997,1090,1075,1115),'PGE2+zatebradine':(1210,1335,1190,1210)}.items():
    rows=(a[y0:y1,x0:x1]<150).sum(axis=1); y=np.where(rows==max(rows))[0].mean()+y0
    print('Pain',name,'mean bar pixel',y,'plotted KCl-response change',round(intercept+slope*y,3))

# Each mouse was measured both after saline and LPS, in the same column
# order (identity checked from the panel 1j raw time series headers).
w=openpyxl.load_workbook(R/'ep3-source.xlsx',data_only=True,read_only=True)
r=list(w['Ext DataFig 1k'].values); groups=np.array([x[3:7] for x in r[6:11]],dtype=float)
h=list(w['Ext DataFig 1j'].iter_rows(min_row=4,max_row=4,max_col=24,values_only=True))[0]
assert h[1:6]==h[7:12] and h[13:18]==h[19:24]
print('EP3 genotype/condition means',r[5][3:7],np.round(groups.mean(0),3))
print('EP3 LPS minus saline, genotype contrast (WT minus deletion),',estimate(groups[:,1]-groups[:,0],groups[:,3]-groups[:,2]))
r=list(w['Fig 4d'].values)
wt=np.array([x[13:18] for x in r[3:27]],dtype=float); casp=np.array([x[19:24] for x in r[3:27]],dtype=float)
print('EP3 neuronal ablation versus WT, within-animal mean 1–3 h,',estimate(np.nanmean(wt,axis=0),np.nanmean(casp,axis=0)))

pg=p[7]; lines=[d['rect'] for d in pg.get_drawings() if d['rect'].width>19 and d['rect'].width<22 and d['rect'].height<0.1 and d['type']=='s'];
for name,y0,ymax,valmax in [('activated area (%)',189.9,82.4,100),('brightness intensity (%)',367.2,258,40)]:
    bars=sorted([r for r in lines if 490<=r.x0<=525 and ymax<=r.y0<y0],key=lambda r:r.x0); assert len(bars)==2
    print('Pain Fig 6',name,'PGE2 / plus EP4 antagonist',*(round((y0-r.y0)*valmax/(y0-ymax),1) for r in bars))

# Panel 1D of the endothelial cell experiment. Compare zero-referenced
# heights; ratio is independent of the units on the linear ordinate.
a=np.asarray(Image.open(R/'endothelial-fig1.jpg').convert('L')); heights=[]
for x0,x1 in [(722,765),(792,838),(870,920),(946,988),(1024,1065),(1105,1150)]:
    v=(a[650:865,x0:x1]<110).sum(axis=1); y=650+np.where(v==v.max())[0].mean(); heights.append(909-y)
print('Endothelial Fig 1D PGE2 EIA, bar heights above zero',heights,'max/control ratio',round(max(heights)/heights[0],2))
