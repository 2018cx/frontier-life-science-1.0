import pandas as pd,numpy as np
from scipy.optimize import curve_fit
from scipy import stats
out=[]
def f(x,top,bottom,logic50,hill):
 return bottom+(top-bottom)/(1+(x/(10**logic50))**hill)
for aid in ['1645849','1645850']:
 d=pd.read_csv(f'/app/analysis/pubchem_{aid}_doseresponse.csv')
 for sid,g in d.groupby('SID'):
  # replicate index inferred by repeated concentration order
  g=g.copy();g['rep']=np.arange(len(g))//11
  for rep,h in g.groupby('rep'):
   x=h.Concentration.to_numpy(float);y=h.Response.to_numpy(float)
   try:
    p0=[0,-80,np.log10(np.median(x)),1]
    popt,pcov=curve_fit(f,x,y,p0=p0,bounds=([-200,-200,-4,0.1],[200,200,3,10]),maxfev=20000)
    out.append({'aid':aid,'sid':sid,'rep':rep,'n':len(h),'top':popt[0],'bottom':popt[1],'log10_IC50':popt[2],'IC50_uM':10**popt[2],'hill':popt[3],'fit_rmse':float(np.sqrt(np.mean((f(x,*popt)-y)**2)))})
   except Exception as e:out.append({'aid':aid,'sid':sid,'rep':rep,'n':len(h),'error':str(e)})
r=pd.DataFrame(out);r.to_csv('/app/analysis/tables/pubchem_dose_response_fits.csv',index=False)
print(r[r.sid==441175910].to_string(index=False));print('\nall fit summary',r.groupby('aid').IC50_uM.describe().to_string())
# compare deucravacitinib fit geometric mean
x=r[(r.aid=='1645849')&(r.sid==441175910)];print('deucrav geometric mean',stats.gmean(x.IC50_uM), 'reported concise 0.0658')
