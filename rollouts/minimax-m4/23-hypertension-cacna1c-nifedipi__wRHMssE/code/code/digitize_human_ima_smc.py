#!/usr/bin/env python3
"""Digitize Figure 8B/C bars from a CC BY article on primary human internal mammary artery SMCs.
This is figure-derived summary data, not raw replicate traces."""
import numpy as np,json
from PIL import Image,ImageDraw
# Bar top pixels from exact-color connected components in the 3x page render.
panelB={'control':323,'retigabine':379,'nifedipine':379,'NNC 55-0396':368}; panelC={'control':359,'retigabine':475,'nifedipine':466,'NNC 55-0396':454}
B0,B1=483.0,253.0 # 0 and 0.8 tick positions
C0,C1=486.5,256.5 # 0 and 30 tick positions
B={k:(B0-v)/(B0-B1)*0.8 for k,v in panelB.items()}; C={k:(C0-v)/(C0-C1)*30 for k,v in panelC.items()}
print('Figure 8B peak F340/F380',B); print('Figure 8C AUC',C)
for k in B: print(k,'peak reduction vs control',1-B[k]/B['control'],'AUC reduction vs control',1-C[k]/C['control'])
# +/-1 pixel sensitivity
for name,base,scale0,scale1,unit in [('peak',B,B0,B1,0.8),('AUC',C,C0,C1,30)]:
 print(name,'+/-1px values')
 for k,v in base.items():
  lo=(scale0-(panelB[k] if name=='peak' else panelC[k])+1)/(scale0-scale1)*unit; hi=(scale0-(panelB[k] if name=='peak' else panelC[k])-1)/(scale0-scale1)*unit
  print(k,lo,hi)
im=Image.open('/app/analysis/data/figshare_32485287_page9_3x.png').convert('RGB'); d=ImageDraw.Draw(im)
for x0,x1,y in [(878,931,323),(958,1010,379),(1038,1089,379),(1118,1168,368),(1330,1382,359),(1409,1461,475),(1489,1541,466),(1568,1620,454)]: d.rectangle((x0,y,x1,y+3),outline=(255,0,0),width=2)
im.crop((760,200,1680,520)).resize((1840,640)).save('/app/analysis/data/figshare_32485287_fig8_digitized_overlay.png')
json.dump({'peak_F340_F380':B,'AUC':C,'peak_reduction_vs_control':{k:1-B[k]/B['control'] for k in B},'AUC_reduction_vs_control':{k:1-C[k]/C['control'] for k in C},'source':'Figure 8B/C, primary human internal mammary artery SMCs, n>=4 per figure legend'},open('/app/analysis/results/human_ima_smc_figure8_digitized.json','w'),indent=1)
