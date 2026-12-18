import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu

models=pd.read_csv('/app/data/depmap_Model.csv')
mut=pd.read_csv('/app/data/depmap_OmicsSomaticMutationsMAFProfile.maf',sep='\t',usecols=['Hugo_Symbol','Protein_Change','Tumor_Sample_Barcode']).query('Hugo_Symbol=="BRAF" and Protein_Change=="p.V600E"')
profiles=pd.read_csv('/app/data/depmap_OmicsProfiles.csv').query('Datatype in ["wes","wgs"]')
pos=set(mut.merge(profiles[['ProfileID','ModelID']],left_on='Tumor_Sample_Barcode',right_on='ProfileID').ModelID)
compounds=pd.read_csv('/app/data/prism_24q2_compounds.csv')
drug=compounds[compounds['Drug.Name'].str.fullmatch('VEMURAFENIB',case=False)]
print('identity chosen only to retrieve measurement\n',drug[['Drug.Name','IDs','dose','screen']].to_string(index=False))
ids=drug.IDs.tolist();assert len(ids)==1, ids
row=pd.read_csv('/app/data/prism_24q2_mfi.csv')
key=row.columns[0]
vem=row[row[key].isin(ids)].rename(columns={key:'IDs'})
print('vemurafenib raw profile',vem.shape,'non-missing lines',vem.notna().sum(axis=1).iloc[0]-1)
# Retain original extended primary compound list for other single-agent identity.
records=[]
for d in drug[['IDs','Drug.Name','dose','screen']].itertuples():
 r=row[row[key].eq(d.IDs)]
 if len(r)!=1:raise ValueError((d.IDs,len(r)))
 a=r.melt(id_vars=[key],var_name='ModelID',value_name='LFC_cb').dropna(subset=['LFC_cb'])
 records.append(a)
out=pd.concat(records,ignore_index=True)
out=out.join(models.set_index('ModelID')[['PatientID','CellLineName','OncotreePrimaryDisease','OncotreeSubtype']],on='ModelID')
out['V600E']=out.ModelID.isin(pos)
out.to_csv('/app/analysis/prism_vemurafenib_profiles.csv',index=False)

def contrast(frame,label):
 a=frame.loc[frame.V600E,'LFC_cb'];b=frame.loc[~frame.V600E,'LFC_cb']
 r=mannwhitneyu(a,b,alternative='less')
 d=dict(group=label,n_pos=len(a),n_neg=len(b),mean_pos=a.mean(),mean_neg=b.mean(),median_pos=a.median(),median_neg=b.median(),U=r.statistic,one_sided_mannwhitney_p=r.pvalue)
 print(d)
 return d
mel=out[out.OncotreePrimaryDisease.eq('Melanoma')]
print('melanoma profiles\n',mel[['ModelID','CellLineName','V600E','LFC_cb']].sort_values('LFC_cb').to_string(index=False))
print('Melanoma patient IDs',mel.PatientID.nunique(),'models',len(mel))
main=[contrast(out,'all_models'),contrast(mel,'melanoma_models')]
for frame,label in [(out,'all'),(mel,'melanoma'),(out[out.OncotreePrimaryDisease.eq('Melanoma') & ~out.CellLineName.str.contains('SKIN')],'melanoma_parental')]:
 patient=frame.groupby('PatientID').agg(LFC_cb=('LFC_cb','mean'),V600E=('V600E','max'),CellLineName=('CellLineName',lambda x:';'.join(x)),ModelID=('ModelID',lambda x:';'.join(x))).reset_index()
 print(label,'patients',patient.V600E.value_counts().to_dict())
 print(patient[patient.V600E].sort_values('LFC_cb').to_string(index=False))
 main.append(contrast(patient,label+'_patient_collapsed'))
 if label in ['melanoma','melanoma_parental']:patient.to_csv('/app/analysis/prism_'+label+'_patients.csv',index=False)
pd.DataFrame(main).to_csv('/app/analysis/prism_vemurafenib_contrasts.csv',index=False)
# Positive control is a raw perturbation profile with same exact within-plate normalization pipeline.
for posname in ['BORTEZOMIB','Bortezomib']:
 b=compounds[compounds['Drug.Name'].str.fullmatch(posname,case=False)]
 if len(b):
  ids=b[b.screen.str.contains('PRIMARY')].IDs.tolist()
  if ids:
   for id in ids:
    r=row[row[key].eq(id)]
    print('positive-control identity',id,'dose',b[b.IDs.eq(id)].dose.to_list())
    if len(r):
     a=r.melt(id_vars=[key],var_name='ModelID',value_name='LFC_cb').dropna()
     print('positive control N',len(a),'median',a.LFC_cb.median(),'mean',a.LFC_cb.mean(),'q05',a.LFC_cb.quantile(.05))
     a.to_csv('/app/analysis/prism_bortezomib_positive_control.csv',index=False)
print('matched genotype examples')
print(out[out.V600E].sort_values('LFC_cb')[['ModelID','CellLineName','OncotreePrimaryDisease','LFC_cb']].head(20).to_string(index=False))
print('largest WT-melanoma responses')
print(mel[~mel.V600E].sort_values('LFC_cb')[['ModelID','CellLineName','LFC_cb']].head(10).to_string(index=False))
