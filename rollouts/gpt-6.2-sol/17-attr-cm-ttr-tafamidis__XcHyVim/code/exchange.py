from pathlib import Path
from collections import defaultdict
import csv, numpy as np,pymupdf
from scipy.optimize import curve_fit
from scipy.stats import mannwhitneyu
P=Path('/app/data/raw'); O=Path('/app/analysis/tables')
d=pymupdf.open(next((P/'dep_2030802_4_files').glob('*.pdf')))
def points(page,cond):
 for v in page.get_drawings():
  if v['type']!='f' or not cond(v):continue
  r=v['rect']; yield v['fill'],(r.x0+r.x1)/2,(r.y0+r.y1)/2
color={(0,0,0):0,(0,.5,.5):5}; a=defaultdict(list)
for rgb,x,y in points(d[12],lambda v:len(v['items']) in (5,6) and v['fill']!=(1,1,1) and v['rect'].x0<380):
 c=color.get(rgb,10); t=round((x-167.88)/4.32); f=(362.28-y)/170.04; a[c,t].append(f)
with open(O/'recombinant_exchange.tsv','w') as fh:
 w=csv.writer(fh,delimiter='\t');w.writerow(['tafamidis_uM','time_h','lowest_marker','highest_marker','mean']);
 for (c,t),v in sorted(a.items()):
  assert len(v)==2;w.writerow([c,t,min(v),max(v),np.mean(v)]);print('WT buffer',c,t, np.round(sorted(v),4))
for c in [0,5,10]:
 x=np.array(sorted(t for drug,t in a if drug==c)); y=np.array([np.mean(a[c,t]) for t in x]);
 k=curve_fit(lambda t,k:1-np.exp(-k*t),x,y,bounds=(0,np.inf))[0][0];print('WT pooled marker apparent rate h-1 plateau=1',c,k,'apparent t50 h' ,np.log(2)/k)
# Patient scatter extracted as secondary near-raw Kex values, already calculated from a single timepoint by depositor.
b=defaultdict(list); labels={(0,0,0):'age-matched control',(0,.5,0):'WT ATTR treated',(1,.5,0):'WT ATTR untreated'}
with open(O/'plasma_exchange_vector.tsv','w') as fh:
 w=csv.writer(fh,delimiter='\t');w.writerow(['group','endogenous_TTR_uM','apparent_kex_h-1']);
 for rgb,x,y in points(d[14],lambda v:len(v['items'])==5 and v['rect'].x0<365):
  group=labels[rgb]; k=(352.8-y)*.005/72; b[group].append(k); w.writerow([group,(x-155.04)*2/61.72,k]);
for k,v in b.items():print('Plasma',k,len(v),np.round(np.quantile(v,[0,.25,.5,.75,1]),6));
for a,h in [('WT ATTR untreated','age-matched control'),('WT ATTR treated','WT ATTR untreated')]: print('Exploratory plasma rank comparison',a,h,mannwhitneyu(b[a],b[h],method='exact'))
print('Methods temperature/assay text')
for i in [2,7]:
 for l in d[i].get_text().splitlines():
  if any(x in l for x in ('37','25','indicated concentrations','same conditions','stabilized')): print(i+1,l)
