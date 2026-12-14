import json, pathlib
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import spearmanr
from sklearn.isotonic import IsotonicRegression

source=pathlib.Path('/app/analysis/raw/pride/Baricitinib_supplement_final.csv')
out=pathlib.Path('/app/analysis/results')
df=pd.read_csv(source)
doses_nm=np.array([3,10,30,100,300,1000,3000,30000],dtype=float)
doses_um=doses_nm/1000
cols=[f'Relative Intensity {int(d)} nM' for d in doses_nm]
aak1=df.loc[df['Gene Name'].eq('AAK1')].iloc[0]
y=aak1[cols].to_numpy(float)

def anchored_3pl(x,bottom,log_ec50,slope):
    return bottom+(1-bottom)/(1+(x/np.exp(log_ec50))**slope)
popt,pcov=curve_fit(anchored_3pl,doses_um,y,p0=[0.05,np.log(.08),1],bounds=([0,np.log(1e-5),.05],[1,np.log(1e3),8]),maxfev=200000)
pred=anchored_3pl(doses_um,*popt)
r2=1-np.sum((y-pred)**2)/np.sum((y-y.mean())**2)
iso=IsotonicRegression(increasing=False,out_of_bounds='clip').fit(doses_um,y)
grid=np.geomspace(doses_um.min(),doses_um.max(),100000)
iso_y=iso.predict(grid)
half_idx=np.where(iso_y<=0.5)[0]
half_depletion_um=float(grid[half_idx[0]]) if len(half_idx) else None

flat=(df[cols].max(axis=1)-df[cols].min(axis=1)<0.35)&(df[cols].min(axis=1)>0.7)
flat_genes=df.loc[flat,'Gene Name'].tolist()
all_3um=df['Relative Intensity 3000 nM'].to_numpy(float)
flat_3um=df.loc[flat,'Relative Intensity 3000 nM'].to_numpy(float)
metrics={
    'source_rows':int(len(df)),
    'aak1_relative_intensity_by_dose_nM':{str(int(d)):float(v) for d,v in zip(doses_nm,y)},
    'aak1_percent_depletion_by_dose_nM':{str(int(d)):float((1-v)*100) for d,v in zip(doses_nm,y)},
    'aak1_spearman_dose_vs_intensity':{'rho':float(spearmanr(doses_um,y).statistic),'p_value':float(spearmanr(doses_um,y).pvalue)},
    'anchored_3pl_fit':{'bottom':float(popt[0]),'EC50_uM':float(np.exp(popt[1])),'slope':float(popt[2]),'R2':float(r2)},
    'isotonic_half_depletion_uM':half_depletion_um,
    'aak1_3uM_percentile_among_all_proteins':float((all_3um<=aak1['Relative Intensity 3000 nM']).mean()*100),
    'aak1_3uM_percentile_among_flat_controls':float((flat_3um<=aak1['Relative Intensity 3000 nM']).mean()*100),
    'all_proteins_3uM_median':float(np.median(all_3um)),
    'all_proteins_3uM_IQR':[float(np.percentile(all_3um,25)),float(np.percentile(all_3um,75))],
    'flat_control_count':int(flat.sum()),
    'flat_control_3uM_median':float(np.median(flat_3um)),
    'flat_control_3uM_IQR':[float(np.percentile(flat_3um,25)),float(np.percentile(flat_3um,75))],
    'flat_controls_with_over_50pct_depletion_at_3uM':int((flat_3um<0.5).sum()),
    'flat_control_genes':flat_genes,
}
(out/'baricitinib_robust_metrics.json').write_text(json.dumps(metrics,indent=2)+'\n')
print(json.dumps({k:v for k,v in metrics.items() if k!='flat_control_genes'},indent=2))
