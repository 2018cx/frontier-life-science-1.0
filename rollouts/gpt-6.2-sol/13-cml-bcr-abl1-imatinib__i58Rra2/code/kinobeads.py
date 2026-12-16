import numpy as np,pandas as pd
from scipy.optimize import least_squares
p='analysis/raw/Imatinib_supplement_final.csv';d=pd.read_csv(p).set_index('Gene Name'); assert d.index.is_unique; x=np.array([0,3,10,30,100,300,1000,3000,30000],float); cols=['Relative Intensity DMSO']+[f'Relative Intensity {int(t)} nM' for t in x[1:]]; P=['ABL1','ABL2','BCR','DDR1','DDR2','KIT','LCK','PDGFRB','SRC','GAPDH']; print('protein rows',len(d),'Lysate',d.Lysate.unique(),'assay',d.Beads.unique());
print('dose',x); out=[]
for g in P:
 y=d.loc[g,cols].astype(float).to_numpy();
 def pred(par):
  logmid,slope,bottom,top=par
  return bottom+(top-bottom)/(1+(x/np.exp(logmid))**slope)
 def fit(use):
  a=least_squares(lambda par:(pred(par)-y)[use],[np.log(200),1,0.05,1.0],bounds=([np.log(.03),0.1,0,0.65],[np.log(3e6),6,0.95,1.7])); return a
 use=np.isfinite(y); a=fit(use); b=fit(use&(y>0)); r=1-np.sum(a.fun*a.fun)/np.sum((y[use]-y[use].mean())**2); vals=(g,round(y[4],3),round(y[5],3),round(y[6],3),round(y[-1],3),round(np.exp(a.x[0]),2),round(r,3),int(sum(y==0)),round(np.exp(b.x[0]),2)); print(*vals); out.append(vals)
pd.DataFrame(out,columns=['gene','relative100nM','relative300nM','relative1000nM','relative30000nM','midpoint_nM','R2','zero_count','midpoint_excluding_zeros_nM']).to_csv('analysis/tables/kinobeads_refits.csv',index=False)
