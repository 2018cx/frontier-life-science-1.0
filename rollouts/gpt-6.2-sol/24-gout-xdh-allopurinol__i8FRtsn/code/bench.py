from PIL import Image
import numpy as np
from scipy.ndimage import label,find_objects
from scipy.optimize import curve_fit
from rdkit import Chem
from rdkit.Chem import Descriptors
import xml.etree.ElementTree as E
P='/app/data/raw/'
def pixels(f,box,kind):
 arr=np.asarray(Image.open(P+'panel_'+f).convert('RGB').crop(box));r,g,b=arr.transpose(2,0,1);m=((r<35)&(g<35)&(b<35)) if kind=='black' else ((g>90)&(g<160)&(r<70)&(b<70));l,_=label(m)
 return sorted([(s[1].start+box[0],s[1].stop+box[0],s[0].start+box[1]) for i,s in enumerate(find_objects(l)) if s[1].stop-s[1].start>60 and (l[s]==i+1).sum()>1000])
for label_name,box,ticks in [('creatinine',(500,0,1550,892),[(1.6,145),(1.2,334),(.8,518),(.4,707),(0,891)]),('urate',(2200,0,3340,892),[(1.6,135),(1.2,319),(.8,511),(.4,698),(0,892)])]:
 slope,b=np.polyfit([y for x,y in ticks],[x for x,y in ticks],1); bars=pixels('0037149_006',box,'black');print('mouse label',label_name,'calibration',slope,b,'bars',bars,'genotypes +/+,+/−,−/−',[round(slope*y+b,3) for _,_,y in bars]);
# Positive colored bars. Empty green segments at high doses are treated as zero at image resolution.
ticks=[(16,39.5),(14,117.5),(12,196),(10,275),(8,353.5),(6,432),(4,510),(2,589),(0,668)]
slope,b=np.polyfit([y for x,y in ticks],[x for x,y in ticks],1);bars=pixels('0135047_002',(920,0,1850,668),'green');ds=np.array([0,.38,.75,1.5,3,6,12,25]);tops=[y for _,_,y in bars];
a=np.asarray(Image.open(P+'panel_0135047_002').convert('RGB'));r,g,z=a.transpose(2,0,1)
for center in [1671,1789]:
 mask=(g[:668,center-27:center+27]>90)&(g[:668,center-27:center+27]<160)&(r[:668,center-27:center+27]<70)&(z[:668,center-27:center+27]<70); idx=np.where(mask.sum(axis=1)>20)[0];tops.append(idx[0] if len(idx) else 668)
readout=np.maximum(0,slope*np.array(tops)+b);print('milk pixels, doses, H2O2 readout, residual fraction',list(zip(ds,tops,np.round(readout,3),np.round(readout/readout[0],3))))
def hill(x,ic,h):return 1/(1+(x/ic)**h)
p,c=curve_fit(hill,ds,readout/readout[0],bounds=([.001,.05],[100,4]));print('milk descriptive normalized Hill fit, IC50-equivalent uM and slope',p,'half control bracket from pixels',ds[np.where(readout>readout[0]/2)[0][-1]],ds[np.where(readout<readout[0]/2)[0][0]])
for n,sel,pat in [('0202572','Table 1','allopurinol'),('0268531','Table 1','allopurinol'),('0045217','Table 3','plasma uric acid')]:
 x=E.parse(P+'pl_'+n); t=next(t for t in x.findall('.//table-wrap') if t.findtext('label')==sel)
 for tr in t.findall('.//tr'):
  cells=[' '.join(''.join(td.itertext()).split()) for td in tr];
  if tr in t.findall('.//thead/tr') or any(pat in cell.lower() for cell in cells):print(n,sel,cells)
 if n=='0202572':
  m=next(Chem.SDMolSupplier(P+'pc_all')); mw=Descriptors.MolWt(m); print('allopurinol MW',mw,'6.5±2.6 ug/mL to µM',np.array([6.5,2.6])*1000/mw)
