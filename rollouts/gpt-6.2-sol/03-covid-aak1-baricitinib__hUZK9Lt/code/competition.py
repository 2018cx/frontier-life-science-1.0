from pathlib import Path
import re
import pandas as pd
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import spearmanr
p=Path(__file__).parent
# Read only assay intensities and sample labels, ignoring authors' fitted estimates/classification.
d=pd.read_csv(p/'raw'/'Baricitinib_supplement_final.csv',usecols=lambda c:c in ['Drug','Lysate','Beads','Gene Name','Intensity Type','DMSO Intensity'] or c.startswith('Relative Intensity'))
print('rows',len(d),'assay contexts',d.groupby(['Drug','Lysate','Beads']).size().to_dict())
cols=[c for c in d if c.startswith('Relative Intensity')]; x=np.array([int(re.search(r'\d+',c)[0]) if 'nM' in c else 0 for c in cols],float)
print('doses nM',x)
def model(par,x):
    bottom,top,logec,hill=par
    return bottom+(top-bottom)/(1+(x/10**logec)**hill)
def fit(x,y):
    return least_squares(lambda par:model(par,x)-y,[0.05,1.,2.,1.], bounds=([0,.4,-2,.2],[.75,1.6,6,4])).x
rec=[]; curves=[]
for gene in ['AAK1','BMP2K','GAK','STK16','JAK1','TYK2','CDK2','MAPK1','GAPDH']:
    row=d.loc[d['Gene Name'].eq(gene)].iloc[0]; y=row[cols].to_numpy(float)
    curves.extend((gene,c,v) for c,v in zip(x,y))
    rr=spearmanr(x,y).statistic
    print(gene,'DMSO',row['DMSO Intensity'],row['Intensity Type'],'relative recovery',np.round(y,4),'Spearman rho',round(rr,4))
    if gene in ['AAK1','BMP2K']:
        a=fit(x,y); r2=1-np.sum((y-model(a,x))**2)/np.sum((y-y.mean())**2)
        loo=[10**fit(np.delete(x,i),np.delete(y,i))[2] for i in range(len(x))];
        extra=10**fit(x[1:],y[1:])[2]
        rec.append((gene,*a[:2],10**a[2],a[3],r2,min(loo),max(loo),extra))
r=pd.DataFrame(rec,columns=['gene','bottom','top','half_displacement_nM','hill','r2','leave_one_out_min_nM','leave_one_out_max_nM','minus_vehicle_nM']); print(r.to_string(index=False)); r.to_csv(p/'tables'/'competition_fits.tsv',sep='\t',index=False)
pd.DataFrame(curves,columns=['gene','nM','relative_recovery']).to_csv(p/'tables'/'competition_curves.tsv',sep='\t',index=False)
