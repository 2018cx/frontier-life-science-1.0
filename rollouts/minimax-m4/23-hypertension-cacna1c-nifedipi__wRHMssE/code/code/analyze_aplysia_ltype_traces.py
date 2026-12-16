#!/usr/bin/env python3
"""Reanalyze public Figshare current/voltage traces (PLOS Comp Biol pcbi.1005376).
These are L-type currents from Aplysia accessory radula closer muscle, not mammalian CACNA1C."""
import pandas as pd,numpy as np,re,json
from scipy import stats,optimize
root='/app/analysis/data/pcbi1005376_s004/Data_Ion_Channels/'
# Headers were recovered from the ODS files and are recorded here from their text cells.
files={
 'control':('ICY_nonif.txt',['91513_28','91513_29','31605_2','31605_3','31605_4','31605_5','81421_6','81421_7','31607_4','31607_5']),
 '10nM':('ICY_10nMnif.txt',['91513_30','91513_31','81421_9','81421_10','31607_7','31607_8']),
 '100nM':('ICY_100nMnif.txt',['91513_34','91513_35','81421_12','81421_13','31607_9','31607_10']),
 '1uM':('ICY_1uMnif.txt',['91513_37','91513_38','31605_7','31605_8','81421_15','81421_16','31607_12','31607_13']),
 '10uM':('ICY_10uMnif.txt',['91513_41','91513_42','31607_12','31607_13']),
 '25uM':('ICY_25uMnif.txt',['81421_18','81421_19','31607_16','31607_17'])}
conc={'control':0,'10nM':1e-8,'100nM':1e-7,'1uM':1e-6,'10uM':1e-5,'25uM':2.5e-5}
rows=[]
for label,(fn,headers) in files.items():
 d=pd.read_csv(root+fn,sep='\t',header=None).dropna(); t=d[0].values
 for j,h in enumerate(headers,1):
  y=d[j].values.astype(float); base=np.median(y[(t>=0)&(t<500)]); step=(t>=527.22)&(t<=5520.66); early=(t>=527.22)&(t<=1500)
  rows.append({'condition':label,'concentration_M':conc[label],'trace':h,'cell':h.split('_')[0],'baseline':base,'peak_inward_raw':y[early].min(),'peak_inward_corrected':y[early].min()-base,'time_peak_ms':t[early][y[early].argmin()],'end_step_corrected':np.median(y[(t>=5000)&(t<=5500)])-base,'step_auc':np.trapezoid(y[step]-base,t[step]),'late_auc':np.trapezoid(y[(t>=2000)&(t<=5500)]-base,t[(t>=2000)&(t<=5500)]),'n_samples':len(y)})
# The 10 uM file repeats trace IDs 31607_12/13 byte-for-byte from the 1 uM file; exclude that copied cell-condition.
r=pd.DataFrame(rows); r=r[~((r.condition=='10uM')&(r.cell=='31607'))].copy(); print('trace-level results'); print(r.to_string(index=False))
# paired cell-level normalization to each cell's control mean
cell=r.groupby(['cell','condition','concentration_M'],as_index=False).agg(peak=('peak_inward_corrected','mean'),end_step=('end_step_corrected','mean'),step_auc=('step_auc','mean'),late_auc=('late_auc','mean'),n_traces=('trace','size'))
ctrl=cell[cell.condition=='control'].set_index('cell')
for metric in ['peak','end_step','step_auc','late_auc']:
 cell['control_'+metric]=cell.cell.map(ctrl[metric]); cell['fraction_'+metric]=cell[metric]/cell['control_'+metric]
print('\ncell-condition means'); print(cell.to_string(index=False))
print('\nnormalized metric summaries')
for metric in ['peak','end_step','step_auc','late_auc']:
 print(metric); print(cell.groupby('condition')[f'fraction_{metric}'].agg(['mean','std','count']).to_string())
# paired comparisons where the same cell has control and condition
out=[]
for cond in ['10nM','100nM','1uM','10uM','25uM']:
 g=cell[cell.condition==cond].dropna(subset=['control_peak'])
 if len(g):
  diff=g.peak-g.control_peak; ratio=g.fraction_peak
  t,p=stats.ttest_rel(g.peak,g.control_peak) if len(g)>1 else (np.nan,np.nan)
  out.append({'condition':cond,'n_cells':len(g),'mean_control_peak':g.control_peak.mean(),'mean_treated_peak':g.peak.mean(),'mean_fraction_control':ratio.mean(),'sd_fraction':ratio.std(ddof=1) if len(g)>1 else np.nan,'paired_t':t,'paired_p':p})
print('\npaired summaries'); print(pd.DataFrame(out).to_string(index=False))
# Hill fit to cell-normalized fractions (control assigned 1 at zero concentration, one point per cell-condition)
fit=cell.dropna(subset=['fraction_late_auc']).copy(); fit.loc[fit.condition=='control','concentration_M']=1e-11
x=fit.concentration_M.values; y=fit.fraction_late_auc.values
def hill(c,ic50,h,bottom): return bottom+(1-bottom)/(1+(c/ic50)**h)
popt,pcov=optimize.curve_fit(hill,x,y,p0=[2e-7,1,0.1],bounds=([1e-10,0.1,0],[1e-4,5,1]))
print('\nHill fit using late-step AUC fraction=bottom+(1-bottom)/(1+(c/IC50)^h): IC50',popt[0],'hill',popt[1],'bottom',popt[2])
# bootstrap cells for rough uncertainty
rng=np.random.default_rng(7); cells=fit.cell.unique(); boots=[]
for _ in range(2000):
 sel=rng.choice(cells,len(cells),replace=True); b=pd.concat([fit[fit.cell==c] for c in sel],ignore_index=True)
 try:
  q,_=optimize.curve_fit(hill,b.concentration_M.values,b.fraction_late_auc.values,p0=popt,bounds=([1e-10,0.1,0],[1e-4,5,1])); boots.append(q)
 except Exception: pass
boots=np.array(boots); print('bootstrap n',len(boots),'IC50 95%',np.quantile(boots[:,0],[.025,.5,.975]),'hill 95%',np.quantile(boots[:,1],[.025,.5,.975]),'bottom 95%',np.quantile(boots[:,2],[.025,.5,.975]))
r.to_csv('/app/analysis/results/aplysia_ltype_trace_metrics.tsv',sep='\t',index=False); cell.to_csv('/app/analysis/results/aplysia_ltype_cell_means.tsv',sep='\t',index=False); pd.DataFrame(out).to_csv('/app/analysis/results/aplysia_ltype_paired_summary.tsv',sep='\t',index=False)
json.dump({'hill_ic50_M':popt[0],'hill_slope':popt[1],'bottom':popt[2],'bootstrap_ic50_ci':np.quantile(boots[:,0],[.025,.5,.975]).tolist(),'response_metric':'late_auc_fraction_control'},open('/app/analysis/results/aplysia_ltype_hill_fit.json','w'),indent=1)
