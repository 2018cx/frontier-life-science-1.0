from xml.etree import ElementTree as ET
import numpy as np, json
from scipy.optimize import least_squares
p='/app/analysis/data/wang_refits.pzfx';ns={'p':'http://graphpad.com/prism/Prism.htm'}
r=ET.parse(p).getroot()
def vals(col):return np.array([float(x.text) for x in col.findall('./p:Subcolumn/p:d',ns) if x.text is not None])
def model(p,x): lo,hi,l50,h=p;return lo+(hi-lo)/(1+10**((l50-x)*h))
out=[]
for t in r.findall('.//p:Table',ns)[:10]:
 name=t.findtext('p:Title',namespaces=ns);x=vals(t.find('./p:XColumn',ns)); y=vals(t.find('./p:YColumn',ns))
 def res(p):return model(p,x)-y
 fits=least_squares(res,[min(y),max(y),np.median(x),1],bounds=([-0.2,0.4,-10,0.1],[0.2,1.2,-3,5]))
 # sensitivity omitting each point
 loo=[]
 for i in range(len(x)):
  xx=np.delete(x,i);yy=np.delete(y,i)
  try:
   z=least_squares(lambda q:model(q,xx)-yy,[min(yy),max(yy),np.median(xx),1],bounds=([-0.2,0.4,-10,0.1],[0.2,1.2,-3,5]))
   loo.append(float(z.x[2]))
  except:pass
 rec={'name':name,'n':len(x),'ic50_nM':10**fits.x[2]*1e9,'logIC50':fits.x[2],'bottom':fits.x[0],'top':fits.x[1],'hill':fits.x[3],'rmse':np.sqrt(np.mean(fits.fun**2)),'loo_ic50_nM':[10**v*1e9 for v in loo]}
 out.append(rec);print(json.dumps(rec))
open('/app/analysis/results/nifedipine_curve_fits.json','w').write(json.dumps(out,indent=2))
