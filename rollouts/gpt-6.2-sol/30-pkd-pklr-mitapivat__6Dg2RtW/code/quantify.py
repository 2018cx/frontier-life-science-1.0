from pathlib import Path
from decimal import Decimal
from scipy.stats import fisher_exact, binomtest
from scipy.optimize import curve_fit
from PIL import Image
import numpy as np
import json
p=Path('data')
# Values transcribed by OCR from Table 59; selected rows. Units are µM and printed percent activation.
assay={'WT':(.013,519.2),'R510Q':(.055,400.5),'R479H':(.016,438.7),'R486W':(.059,628),'G37E':(.521,131.1),'R532W':(.009,392.3),'PKM2':(.038,587.4),'PKL':(.037,292.6)}
for k,(ac,e) in assay.items():print(k,'AC50 nM',round(ac*1000,2),'reported percent activation',e,'AC50/WT',round(ac/assay['WT'][0],2))
# Digitize isolated marker centers in three data series near 150 minutes, Fig. 12.
# Horizontal scale from ticks at x=172, 258, 344, 430 and 516 for 50..250 min.
# Vertical gridline centers at y=30 (100%) and 349 (0%); the black shapes
# are the filled circle, filled square and open square shown in the key.
im=np.asarray(Image.open(p/'fda-133-0.png'))[:,:,0]
for name,box in [('WT',(339,357,107,125)),('R510Q+drug',(337,357,155,176)),('R510Q no drug',(337,359,329,348))]:
 x0,x1,y0,y1=box; yy,xx=np.where(im[y0:y1,x0:x1]<60); x=x0+(xx.min()+xx.max())/2;y=y0+(yy.min()+yy.max())/2
 print('heat panel',name,'minutes approx',round(50+(x-172)*50/86),'percent initial activity approx',round((349-y)*100/319))
trial=json.loads((p/'trial_placebo').read_text())
out=trial['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
m=out[0];print('trial endpoint',m['title'],m['description'].split('The baseline')[0]);
N={q['groupId']:int(q['value']) for q in m['denoms'][0]['counts']}; n={q['groupId']:int(Decimal(q['value'])*N[q['groupId']]/100) for q in m['classes'][0]['categories'][0]['measurements']}
rows=[]
for g in m['groups']:
 i=g['id']; print(g['title'],n[i],N[i]); rows.append([n[i],N[i]-n[i]])
print('two-sided Fisher',fisher_exact(rows).pvalue, 'risk difference',n['OG001']/N['OG001']-n['OG000']/N['OG000']);
for idx in [4,5,6]:
 m=out[idx];print(m['title'],m['unitOfMeasure'],[(q['groupId'],q['value']) for q in m['classes'][0]['categories'][0]['measurements']])
print('trial eligibility restrictions:',[l for l in trial['protocolSection']['eligibilityModule']['eligibilityCriteria'].splitlines() if 'alleles' in l or 'R479H' in l])
# Pooled counts transcribed from FDA PDF page 226, Table 113; no placebo group.
print('one or more missense combined',14+5,32+10)
for a,b in [(14,32),(5,10),(0,10),(2,14),(5,5)]:
 ci=binomtest(a,b).proportion_ci();print('early study subgroup',a,b,'exact 95% CI',round(ci.low,3),round(ci.high,3))
