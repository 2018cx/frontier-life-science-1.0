import csv,json,re,numpy as np
from scipy.optimize import least_squares
f='/app/data/pubchem_aid1963593.csv'; targets={'2083','3779','2244'}; rows={}
with open(f,errors='replace',newline='') as h:
    r=csv.reader(h); hdr=next(r)
    for row in r:
        if len(row)>5 and row[2] in targets and row[2] not in rows:
            rows[row[2]]=dict(zip(hdr,row))
def fit(d,rep=1):
    pts=[]
    for k,v in d.items():
        m=re.match(rf'Ratio-Activity at ([0-9.]+) uM-Replicate_{rep}$',k)
        if m and v: pts.append((float(m.group(1)),float(v)))
    pts=sorted(pts); x=np.array([p[0] for p in pts]); y=np.array([p[1] for p in pts])
    def fun(p):
        top,logec,h=p; return top*x**h/(10**(logec*h)+x**h)-y
    z=least_squares(fun,[100,-1.5,1],bounds=([0,-5,0.1],[250,2,6]),loss='soft_l1',f_scale=10)
    pred=fun(z.x)+y; r2=1-np.sum((pred-y)**2)/np.sum((y-y.mean())**2)
    return {'cid':d['PUBCHEM_CID'],'sid':d['PUBCHEM_SID'],'outcome':d['PUBCHEM_ACTIVITY_OUTCOME'],'n_points':len(pts),'min_response_pct':float(min(y)),'max_response_pct':float(max(y)),'response_range_pct':float(max(y)-min(y)),'fit_EC50_uM':float(10**z.x[1]),'fit_top':float(z.x[0]),'hill':float(z.x[2]),'fit_R2':float(r2)}
out={}
for cid in ['2083','3779','2244']:
    for rep in [1,2,3]: out[f'{cid}_rep{rep}']=fit(rows[cid],rep)
print(json.dumps(out,indent=2))
open('/app/data/tox21_controls.json','w').write(json.dumps(out,indent=2))
