import csv,re,json,numpy as np
from scipy.optimize import least_squares
f='/app/data/pubchem_aid1963593.csv'
with open(f,errors='replace',newline='') as h:
    r=csv.reader(h); hdr=next(r)
    row=next(x for x in r if len(x)>2 and x[2]=='2083' and x[1]=='144207998')
d=dict(zip(hdr,row)); reps={}
for rep in [1,2,3]:
    pts=[]
    for k,v in d.items():
        m=re.match(rf'Ratio-Activity at ([0-9.]+) uM-Replicate_{rep}$',k)
        if m and v: pts.append((float(m.group(1)),float(v)))
    pts=sorted(pts); x=np.array([p[0] for p in pts]); y=np.array([p[1] for p in pts])
    # Fixed-zero, variable-top Hill fit to normalized % activity; robust to high-dose plateaus.
    def fun_fixed(p):
        top,logec,h=p; return top*x**h/(10**(logec*h)+x**h)-y
    fit_fixed=least_squares(fun_fixed,[100,-1.5,1],bounds=([40,-5,0.1],[180,1,6]),loss='soft_l1',f_scale=10)
    # Sensitivity: also restrict to <=20 uM where tissue toxicity/drop-off is absent.
    mask=x<=20; xt=x[mask]; yt=y[mask]
    def fun_trim(p):
        top,logec,h=p; return top*xt**h/(10**(logec*h)+xt**h)-yt
    fit_trim=least_squares(fun_trim,[100,-1.5,1],bounds=([40,-5,0.1],[180,1,6]),loss='soft_l1',f_scale=10)
    reps[rep]={
      'points':pts,
      'fit_fixed_zero':{'EC50_uM':float(10**fit_fixed.x[1]),'top':float(fit_fixed.x[0]),'hill':float(fit_fixed.x[2]),'rmse':float(np.sqrt(np.mean(fun_fixed(fit_fixed.x)**2)))},
      'fit_fixed_zero_le20uM':{'EC50_uM':float(10**fit_trim.x[1]),'top':float(fit_trim.x[0]),'hill':float(fit_trim.x[2]),'rmse':float(np.sqrt(np.mean(fun_trim(fit_trim.x)**2)))},
      'reported_by_assay':float(d[f'Potency-Replicate_{rep}']),
      'reported_efficacy_pct':float(d[f'Efficacy-Replicate_{rep}'])
    }
fixed=[reps[i]['fit_fixed_zero']['EC50_uM'] for i in reps]
trim=[reps[i]['fit_fixed_zero_le20uM']['EC50_uM'] for i in reps]
rep=[reps[i]['reported_by_assay'] for i in reps]
out={'sid':144207998,'cid':2083,'replicates':reps,'my_fixed_zero_mean_EC50_uM':float(np.mean(fixed)),'my_fixed_zero_range':[min(fixed),max(fixed)],'my_trim_mean_EC50_uM':float(np.mean(trim)),'my_trim_range':[min(trim),max(trim)],'assay_reported_range':[min(rep),max(rep)]}
print(json.dumps({k:v for k,v in out.items() if k!='replicates'},indent=2))
for k,v in reps.items():print(k,v['fit_fixed_zero'],v['fit_fixed_zero_le20uM'],'reported',v['reported_by_assay'])
open('/app/data/tox21_fit.json','w').write(json.dumps(out,indent=2))
