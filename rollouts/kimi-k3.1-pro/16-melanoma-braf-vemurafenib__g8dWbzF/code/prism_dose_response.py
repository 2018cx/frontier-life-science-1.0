import pandas as pd
import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit
from scipy.stats import mannwhitneyu, spearmanr
from pathlib import Path
import requests

t=pd.read_csv('/app/data/prism_20q2_secondary_treatment.csv')
v=t[t.name.str.fullmatch('vemurafenib',case=False,na=False)]
plate=pd.Series(v.column_name.str.split(':').str[0].str.split('::').str[0].values,index=v.index)
t=t.assign(base=t.column_name.str.split(':').str[0])
v=t[t.name.str.fullmatch('vemurafenib',case=False,na=False)]
base_to_plate=plate.to_dict()
plate_to_base={v.loc[k,'base']:k for k in base_to_plate}
needed=set(v.base)
controls=t[(t.base.str.split('::').str[0].isin(set(base_to_plate.values()))) & (t.perturbation_type.isin(['vehicle_control','positive_control']))]
cols=set(v.column_name)|set(controls.column_name)
me=pd.read_csv('/app/data/prism_20q2_secondary_cell_meta.csv').dropna(subset=['depmap_id'])
rows=set(me.row_name)
# Read the wide matrix in row blocks to preserve raw MFI cells needed.
use=[]
for frame in pd.read_csv('/app/data/prism_20q2_secondary_mfi.csv',chunksize=100):
 q=frame[frame.iloc[:,0].isin(rows)]
 if len(q):use.append(q)
raw=pd.concat(use).rename(columns={use[0].columns[0]:'row_name'})
raw=raw[['row_name']+[c for c in raw.columns if c in cols]]
raw=me.add_suffix('_cell').join(raw.set_index('row_name'),on='row_name_cell',how='inner').rename(columns={'depmap_id_cell':'ModelID','row_name_cell':'row_name'})
print('raw',raw.shape,'drug columns',sum(c in raw.columns for c in v.column_name),'vehicle columns',sum(c in raw.columns for c in controls[controls.perturbation_type=='vehicle_control'].column_name))
models=pd.read_csv('/app/data/depmap_Model.csv').set_index('ModelID')
raw['CellLineName']=raw.ModelID.map(models.CellLineName)
raw['OncotreePrimaryDisease']=raw.ModelID.map(models.OncotreePrimaryDisease)
raw['PatientID']=raw.ModelID.map(models.PatientID)
mut=pd.read_csv('/app/data/depmap_OmicsSomaticMutationsMAFProfile.maf',sep='\t',usecols=['Hugo_Symbol','Protein_Change','Tumor_Sample_Barcode']).query('Hugo_Symbol=="BRAF" and Protein_Change=="p.V600E"')
pr=pd.read_csv('/app/data/depmap_OmicsProfiles.csv').query('Datatype in ["wes","wgs"]')
pos=set(mut.merge(pr[['ProfileID','ModelID']],left_on='Tumor_Sample_Barcode',right_on='ProfileID').ModelID)
raw['V600E']=raw.ModelID.isin(pos)
long=[]
for plate,vs in v.groupby('base'):
 controls_p=controls[controls.column_name.str.split('::').str[0].isin([base_to_plate[plate]])]
 poscols=controls_p[controls_p.perturbation_type=='vehicle_control'].column_name.tolist()
 controlcols=[c for c in poscols if c in raw.columns]
 assert controlcols,plate
 for c in v[v.base==plate].itertuples():
  if c.column_name not in raw.columns:continue
  z=raw[['ModelID','CellLineName','OncotreePrimaryDisease','PatientID','V600E',c.column_name]].copy()
  z['control_MFI']=raw[controlcols].median(axis=1).values
  z=z.rename(columns={c.column_name:'MFI'})
  z['dose']=c.dose;z['base']=plate;z['normalized_MFI']=z.MFI/z.control_MFI
  long.append(z)
obs=pd.concat(long,ignore_index=True)
obs=obs[obs.MFI.notna() & obs.control_MFI.notna() & (obs.control_MFI>0)]
obs['log2_viability_lfc']=np.log2(obs.normalized_MFI)
obs.to_csv('/app/analysis/prism_secondary_vemurafenib_normalized.csv',index=False)
print('normalized wells',obs.shape,'doses',obs.groupby(['base','dose']).size().to_string())

def model(p,x):
 bottom,top,logIC50,hill=p
 return bottom+(top-bottom)/(1+np.exp((np.log(np.maximum(x,1e-5)/10**logIC50)*hill)))

rowsout=[]
for mid,g in obs.groupby('ModelID'):
 y=g.set_index(['base','dose']).normalized_MFI.unstack().T.sort_index().to_numpy()
 doses=np.array(sorted(g.dose.unique()))
 y=g.pivot_table(index='dose',columns='base',values='normalized_MFI',aggfunc='mean').to_numpy()
 yy=np.tile(y[:,None],(1,3)) if y.shape[1]==1 else y
 xx=np.tile(np.log2(doses[:,None]),(1,yy.shape[1]))
 # Logistic response on log2 MFI y per well: top=0 untreated is natural;
 # allow a per-line top and bottom, common IC50 and steepness.
 z=g[['base','dose','MFI','control_MFI']].copy();z['log2_response']=np.log2(z.MFI/z.control_MFI)
 X=np.log2(z.dose.to_numpy());Y=z.log2_response.to_numpy()
 try:
  def residual(p):
   bottom,top,l50,h=p
   pred=bottom+(top-bottom)/(1+np.exp((X-l50)*h))
   return np.clip(pred-Y,-20,20)
  fit=least_squares(residual,[ -4.,0.,1.,1.],bounds=([-15,-3,np.log2(doses.min())-4,0.05],[6,3,np.log2(doses.max())+8,5]),max_nfev=5000)
  bottom,top,l50,h=fit.x
  conc=np.logspace(np.log2(doses.min()),np.log2(doses.max()),1000) if False else np.logspace(np.log2(doses.min())*0,0)
  grid=np.linspace(np.log2(doses.min()),np.log2(doses.max()),200)
  responses=bottom+(top-bottom)/(1+np.exp((grid-l50)*h))
  # AUC in the drug scale [0,10 uM], lower values mean more inhibition.
  dg=np.linspace(0,10,1001);rr=bottom+(top-bottom)/(1+np.exp((np.log2(np.maximum(dg,1e-6))-l50)*h));auc=np.trapezoid(rr,dg)
  rowsout.append(dict(ModelID=mid,n=len(g),bottom=bottom,top=top,log2_IC50=log2(10**l50) if False else l50*0+l50/np.log(10),IC50_uM=2**l50,hill=h,log2_AUC_0_10=auc,rmse=float(np.sqrt(np.mean(residual(fit.x)**2))),V600E=g.V600E.iloc[0],CellLineName=g.CellLineName.iloc[0],OncotreePrimaryDisease=g.OncotreePrimaryDisease.iloc[0],PatientID=g.PatientID.iloc[0]))
 except Exception as error:print('failed fit',mid,str(error))
fits=pd.DataFrame(rowsout)
fits.to_csv('/app/analysis/prism_secondary_curves.csv',index=False)
print('N curves',fits.shape);print(fits.groupby(['V600E']).log2_AUC_0_10.agg(['count','mean','median']))
print('curves control separation\n',fits[['ModelID','CellLineName','OncotreePrimaryDisease','V600E','log2_AUC_0_10','IC50_uM','rmse']].sort_values('log2_AUC_0_10').head(30).to_string(index=False))
mel=fits[fits.OncotreePrimaryDisease=='Melanoma']
print('melanoma curves\n',mel[['ModelID','CellLineName','V600E','log2_AUC_0_10','IC50_uM','rmse']].sort_values('log2_AUC_0_10').to_string(index=False))
for frame,name in [(fits,'all'),(mel,'melanoma')]:
 a=frame[frame.V600E].log2_AUC_0_10.dropna();b=frame[~frame.V600E].log2_AUC_0_10.dropna()
 print(name,'dose-response contrast',len(a),len(b),'medians',a.median(),b.median(),'means',a.mean(),b.mean(),mannwhitneyu(a,b,alternative='less'))
# Fixed-dose summaries mitigate instability when curves saturate.
for dose in [2.5,10]:
 z=obs[obs.dose==dose].groupby('ModelID').agg(log2_response=('log2_viability_lfc','mean'),V600E=('V600E','max'),OncotreePrimaryDisease=('OncotreePrimaryDisease','first'),CellLineName=('CellLineName','first')).reset_index()
 print('fixed dose',dose,'all',mannwhitneyu(z[z.V600E].log2_response,z[~z.V600E].log2_response,alternative='less'))
 mel=z[z.OncotreePrimaryDisease=='Melanoma'];print('melanoma dose response\n',mel.groupby('V600E').log2_response.agg(['count','mean','median']))
 print('melanoma fixed dose',mannwhitneyu(mel[mel.V600E].log2_response,mel[~mel.V600E].log2_response,alternative='less'))
 z.to_csv(f'/app/analysis/prism_secondary_{dose}_response.csv',index=False)
