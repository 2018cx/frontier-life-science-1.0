# Fixed source columns, reconstructed using only named MTS010 screens.
import pandas as pd
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import mannwhitneyu
meta=pd.read_csv('/app/data/prism_20q2_secondary_treatment.csv')
drug=meta[(meta.screen_id=='MTS010')&(meta.name.str.fullmatch('vemurafenib',case=False,na=False))]
needed=set(zip(drug.detection_plate,drug.dose))
controls=meta[(meta.screen_id=='MTS010')&(meta.detection_plate.isin(drug.detection_plate))&(meta.perturbation_type=='vehicle_control')]
cols=set(drug.column_name)|set(controls.column_name)
cm=pd.read_csv('/app/data/prism_20q2_secondary_cell_meta.csv').dropna(subset=['depmap_id']).drop_duplicates('row_name')
use=[]
for x in pd.read_csv('/app/data/prism_20q2_secondary_mfi.csv',chunksize=100):
 q=x[x.iloc[:,0].isin(cm.row_name)]
 if len(q):use.append(q)
r0=pd.concat(use)
r=r0.set_index('Unnamed: 0')[list(cols)]
r.index=r.index.map(cm.set_index('row_name').depmap_id)
r=r.join(cm.set_index('row_name').primary_tissue)
r=r.join(cm.set_index('row_name').ccle_name)
models=pd.read_csv('/app/data/depmap_Model.csv').set_index('ModelID')
pro=pd.read_csv('/app/data/depmap_OmicsProfiles.csv').query('Datatype in ["wes","wgs"]')
maf=pd.read_csv('/app/data/depmap_OmicsSomaticMutationsMAFProfile.maf',sep='\t',usecols=['Hugo_Symbol','Protein_Change','Tumor_Sample_Barcode']).query('Hugo_Symbol=="BRAF" and Protein_Change=="p.V600E"')
pos=set(maf.merge(pro[['ProfileID','ModelID']],left_on='Tumor_Sample_Barcode',right_on='ProfileID').ModelID)
print('data',r.shape)
print('presence drug cols',sum(meta.column_name.isin(r.columns)),len(drug))
out=[]
for row in r.itertuples():
 vals=pd.Series(row._asdict());mid=row.Index;n=pd.to_numeric(vals[drug.column_name],errors='coerce');z=pd.to_numeric(vals[controls.column_name],errors='coerce')
 frames=[]
 for c in drug.column_name:
  plate=meta[meta.column_name==c].detection_plate.iloc[0]
  c0=controls[controls.detection_plate==plate].column_name.to_list();ctl=pd.to_numeric(vals[c0]).median()
  dose=meta[meta.column_name==c].dose.iloc[0]
  frames.append((c,dose,ctl,pd.to_numeric(vals[c])))
 tmp=pd.DataFrame(frames,columns=['col','dose','ctrl','mfi'])
 tmp['log2_response']=np.log2(tmp.mfi/tmp.ctrl)
 X=np.log2(tmp.dose.to_numpy());Y=tmp.log2_response.to_numpy()
 def residual(p):
  bottom,top,l50,h=p
  return bottom+(top-bottom)/(1+np.exp((X-l50)*h))-Y
 try:
  fit=least_squares(residual,[-3,0,-2,1],bounds=([-30,-3,-16,.05],[6,3,10,5]))
  bottom,top,l50,h=fit.x
  grid=np.linspace(np.log2(.00061),np.log2(10),10000)
  Yc=bottom+(top-bottom)/(1+np.exp((grid-l50)*h))
  out.append(dict(ModelID=mid,ic50_log2=l50,IC50_uM=2**l50,response_auc=np.trapz(Yc,grid),bottom=bottom,top=top,rmse=np.sqrt(np.mean(residual(fit.x)**2)),primary_tissue=row.primary_tissue,CellLineName=row.ccle_name,V600E=mid in pos))
 except Exception as e:print('fit failed',mid,e)
o=pd.DataFrame(out);o.to_csv('/app/analysis/prism_secondary_vemurafenib_final_curves.csv',index=False)
mel=o[o.primary_tissue=='skin']
print('curve contrast melanoma',o[o.V600E].response_auc.median(),o[~o.V600E].response_auc.median(),mannwhitneyu(o[o.V600E].response_auc,o[~o.V600E].response_auc,alternative='less'))
print('curve contrast skin',mel[mel.V600E].response_auc.median(),mel[~mel.V600E].response_auc.median(),mannwhitneyu(mel[mel.V600E].response_auc,mel[~mel.V600E].response_auc,alternative='less'))
print(mel[['ModelID','CellLineName','V600E','IC50_uM','response_auc','rmse']].sort_values('response_auc').to_string(index=False))
