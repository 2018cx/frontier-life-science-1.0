import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt

OUT=Path('/app/analysis/outputs')
OUT.mkdir(parents=True,exist_ok=True)

# Primary data: Tomoi et al., 1988, DOI 10.1254/fpj.92.105.
# Values below are transcribed from Table 2, not from its discussion.
histamine=pd.DataFrame({
    'omeprazole_uM':[0.01,0.1,0.32,1.0,10.0],
    'omp_exp1':[107.7,81.5,40.9,16.9,5.5],
    'omp_exp2':[108.4,96.7,50.8,23.0,6.3],
    'fam_exp1':[88.7,74.1,47.5,24.7,14.1],
    'fam_exp2':[97.2,80.7,49.7,23.7,11.4],
})
histamine['omp_mean']=histamine[['omp_exp1','omp_exp2']].mean(axis=1)
histamine['fam_mean']=histamine[['fam_exp1','fam_exp2']].mean(axis=1)
histamine.to_csv(OUT/'histamine_table2.csv',index=False)

mg_atpase=pd.DataFrame({
    'omeprazole_uM':[0,1,10,100],
    'omp_activity':[28.3,27.9,26.9,23.4],
    'omp_sem':[0.25,14,13,17],
    'omp_pct_control':[100,98.6,95.1,82.7],
})
mg_atpase.to_csv(OUT/'mg_atpase_table1.csv',index=False)
fam_mg_atpase=pd.DataFrame({
    'famotidine_uM':[0,10,100],
    'fam_activity':[28.3,27.0,26.8],
    'fam_sem':[0.25,14,16],
    'fam_pct_control':[100,95.4,94.7],
})
fam_mg_atpase.to_csv(OUT/'mg_atpase_famotidine_table1.csv',index=False)

# Figure 5 calibration: centers of the printed y-axis labels in an 8x render.
fig5_label_values=np.array([80.,60.,40.,20.,0.])
fig5_label_pixels=np.array([431.3,625.5,824.8,1023.9,1218.2])
fig5_slope,fig5_intercept=np.polyfit(fig5_label_values,fig5_label_pixels,1)
# Tops of the hatched omeprazole bars; the 100-uM top is the lower edge of hatching,
# excluding the error-bar cap below it.
fig5_bar_top_pixels=np.array([526.0,826.0,1345.0])
fig5_x=np.array([1.,10.,100.])
fig5_y=(fig5_bar_top_pixels-fig5_intercept)/fig5_slope

# Figure 6 calibration: centers of printed 100, 50 and 0 labels.
fig6_label_values=np.array([100.,50.,0.])
fig6_label_pixels=np.array([111.9,706.8,1304.7])
fig6_slope,fig6_intercept=np.polyfit(fig6_label_values,fig6_label_pixels,1)
# Marker centers read on a coordinate-overlaid 8x render. X positions use tick centers.
fig6_omp_x=np.array([0.01,0.1,1.,10.])
fig6_omp_center_pixels=np.array([118.,160.,615.,1210.])
fig6_omp_y=(fig6_omp_center_pixels-fig6_intercept)/fig6_slope
fig6_fam_x=np.array([10.,100.])
fig6_fam_center_pixels=np.array([225.,115.])
fig6_fam_y=(fig6_fam_center_pixels-fig6_intercept)/fig6_slope

pd.DataFrame({'omeprazole_uM':fig5_x,'bar_top_pixel':fig5_bar_top_pixels,'remaining_activity_pct':fig5_y}).to_csv(OUT/'fig5_enzyme_digitized.csv',index=False)
pd.DataFrame({'omeprazole_uM':fig6_omp_x,'marker_center_pixel':fig6_omp_center_pixels,'aminopyrine_pct_control':fig6_omp_y}).to_csv(OUT/'fig6_dbcamp_omeprazole_digitized.csv',index=False)
pd.DataFrame({'famotidine_uM':fig6_fam_x,'marker_center_pixel':fig6_fam_center_pixels,'aminopyrine_pct_control':fig6_fam_y}).to_csv(OUT/'fig6_dbcamp_famotidine_digitized.csv',index=False)

def remaining_curve(x,top,bottom,ic50,hill):
    return bottom+(top-bottom)/(1+(x/ic50)**hill)

def enzyme_curve(x,bottom,ic50,hill):
    return bottom+(100-bottom)/(1+(x/ic50)**hill)

def enzyme_curve_hill1(x,bottom,ic50):
    return bottom+(100-bottom)/(1+x/ic50)

def fit_remaining(x,y,fix_top=False):
    x=np.asarray(x,float);y=np.asarray(y,float)
    if fix_top:
        p0=[max(-30,min(y)-10),np.median(x),1.]
        bounds=([-100,1e-5,0.05],[100,1e5,10])
        popt,pcov=curve_fit(enzyme_curve_hill1,x,y,p0=[-20,np.median(x)],bounds=([-50,1e-5],[50,1e5]),maxfev=200000)
        pred=enzyme_curve_hill1(x,*popt)
        return {'top':100.,'bottom':popt[0],'ic50':popt[1],'hill':1.0,'r2':float(1-np.sum((y-pred)**2)/np.sum((y-y.mean())**2))}
    p0=[max(y)+5,min(y)-5,np.median(x),1.]
    bounds=([-50,-100,1e-5,0.05],[200,100,1e5,10])
    popt,pcov=curve_fit(remaining_curve,x,y,p0=p0,bounds=bounds,maxfev=200000)
    pred=remaining_curve(x,*popt)
    return {'top':popt[0],'bottom':popt[1],'ic50':popt[2],'hill':popt[3],'r2':float(1-np.sum((y-pred)**2)/np.sum((y-y.mean())**2))}


def loglinear_ic50(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    for i in range(len(x)-1):
        if (y[i]-50)*(y[i+1]-50)<=0 and y[i]!=y[i+1]:
            fraction=(y[i]-50)/(y[i]-y[i+1])
            return float(np.exp(np.log(x[i])+fraction*(np.log(x[i+1])-np.log(x[i]))))
    return None

nonparametric={
    'enzyme_omeprazole':loglinear_ic50(fig5_x,fig5_y),
    'histamine_omeprazole_mean':loglinear_ic50(histamine.omeprazole_uM,histamine.omp_mean),
    'histamine_omeprazole_exp1':loglinear_ic50(histamine.omeprazole_uM,histamine.omp_exp1),
    'histamine_omeprazole_exp2':loglinear_ic50(histamine.omeprazole_uM,histamine.omp_exp2),
    'dbcamp_omeprazole':loglinear_ic50(fig6_omp_x,fig6_omp_y),
}

fits={
    'enzyme_omeprazole':fit_remaining(fig5_x,fig5_y,True),
    'histamine_omeprazole_mean':fit_remaining(histamine.omeprazole_uM,histamine.omp_mean),
    'histamine_omeprazole_exp1':fit_remaining(histamine.omeprazole_uM,histamine.omp_exp1),
    'histamine_omeprazole_exp2':fit_remaining(histamine.omeprazole_uM,histamine.omp_exp2),
    'dbcamp_omeprazole':fit_remaining(fig6_omp_x,fig6_omp_y,False),
}

# Sensitivity to a conservative +/-2 percentage-point digitization displacement.
sensitivity={}
for name,x,y,fix in [
    ('enzyme_omeprazole',fig5_x,fig5_y,True),
    ('histamine_omeprazole_mean',histamine.omeprazole_uM.to_numpy(),histamine.omp_mean.to_numpy(),False),
    ('dbcamp_omeprazole',fig6_omp_x,fig6_omp_y,False),
]:
    vals=[]
    for delta in [-2,2]:
        f=fit_remaining(x,np.asarray(y)+delta,fix)
        vals.append(f['ic50'])
    sensitivity[name]={'ic50_minus2pp':vals[0],'ic50_plus2pp':vals[1]}

result={
    'source':{'doi':'10.1254/fpj.92.105','title':'Effects of omeprazole and famotidine on (H+-K+) ATPase and acid secretion in rabbit gastric glands','figures':['Fig. 5','Fig. 6'],'tables':['Table 1','Table 2']},
    'fig5_calibration':{'slope_pixels_per_percent':float(fig5_slope),'intercept_pixels':float(fig5_intercept),'remaining_activity_pct':fig5_y.tolist()},
    'fig6_calibration':{'slope_pixels_per_percent':float(fig6_slope),'intercept_pixels':float(fig6_intercept),'omeprazole_pct_control':fig6_omp_y.tolist(),'famotidine_pct_control':fig6_fam_y.tolist()},
    'fits':fits,
    'nonparametric_loglinear_ic50_uM':nonparametric,
    'nonparametric_ic50_ratio_histamine_over_dbcamp':nonparametric['histamine_omeprazole_mean']/nonparametric['dbcamp_omeprazole'],
    'nonparametric_digitization_sensitivity_ic50_uM':{name:{'minus2pp':loglinear_ic50(x,np.asarray(y)-2),'plus2pp':loglinear_ic50(x,np.asarray(y)+2)} for name,x,y in [('enzyme_omeprazole',fig5_x,fig5_y),('histamine_omeprazole_mean',histamine.omeprazole_uM.to_numpy(),histamine.omp_mean.to_numpy()),('dbcamp_omeprazole',fig6_omp_x,fig6_omp_y)]},
    'digitization_sensitivity':sensitivity,
    'ic50_ratio_histamine_over_dbcamp':fits['histamine_omeprazole_mean']['ic50']/fits['dbcamp_omeprazole']['ic50'],
    'mg_atpase_omeprazole_100uM_remaining_pct':float(mg_atpase.omp_pct_control.iloc[-1]),
}
(OUT/'functional_fits.json').write_text(json.dumps(result,indent=2))

fig,axes=plt.subplots(1,3,figsize=(13,4))
ax=axes[0]
ax.scatter(fig5_x,fig5_y,color='black',label='digitized Fig. 5')
xx=np.logspace(0,2,300);f=fits['enzyme_omeprazole'];ax.plot(xx,enzyme_curve_hill1(xx,f['bottom'],f['ic50']),label='Hill=1 fit')
ax.set_xscale('log');ax.set_xlabel('omeprazole (µM)');ax.set_ylabel('H+/K+-ATPase activity (% control)');ax.legend(fontsize=8)
ax=axes[1]
ax.scatter(histamine.omeprazole_uM,histamine.omp_mean,color='black',label='mean of 2 experiments')
ax.scatter(histamine.omeprazole_uM,histamine.omp_exp1,marker='x',label='exp 1')
ax.scatter(histamine.omeprazole_uM,histamine.omp_exp2,marker='+',label='exp 2')
f=fits['histamine_omeprazole_mean'];xx=np.logspace(-2,1,300);ax.plot(xx,remaining_curve(xx,f['top'],f['bottom'],f['ic50'],f['hill']))
ax.set_xscale('log');ax.set_xlabel('omeprazole (µM)');ax.set_ylabel('histamine-stimulated uptake (% control)');ax.legend(fontsize=8)
ax=axes[2]
ax.scatter(fig6_omp_x,fig6_omp_y,color='black',label='omeprazole')
ax.scatter(fig6_fam_x,fig6_fam_y,facecolors='none',edgecolors='black',label='famotidine')
f=fits['dbcamp_omeprazole'];xx=np.logspace(-3,1,300);ax.plot(xx,remaining_curve(xx,f['top'],f['bottom'],f['ic50'],f['hill']))
ax.set_xscale('log');ax.set_xlabel('inhibitor (µM)');ax.set_ylabel('db-cAMP-stimulated uptake (% control)');ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(OUT/'functional_fits.png',dpi=180);plt.close(fig)
print(json.dumps(result,indent=2))
