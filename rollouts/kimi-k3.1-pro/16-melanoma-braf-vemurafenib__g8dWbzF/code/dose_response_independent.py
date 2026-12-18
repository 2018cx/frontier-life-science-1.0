import pandas as pd
from scipy.stats import mannwhitneyu
fits=pd.read_csv('/app/analysis/prism20q2_vemurafenib_fits.csv')
models=pd.read_csv('/app/data/depmap_Model.csv')
profiles=pd.read_csv('/app/data/depmap_OmicsProfiles.csv').query('Datatype in ["wes","wgs"]')
mut=pd.read_csv('/app/data/depmap_OmicsSomaticMutationsMAFProfile.maf',sep='\t',usecols=['Hugo_Symbol','Protein_Change','Tumor_Sample_Barcode']).query('Hugo_Symbol=="BRAF" and Protein_Change=="p.V600E"')
pos=set(mut.merge(profiles[['ProfileID','ModelID']],left_on='Tumor_Sample_Barcode',right_on='ProfileID').ModelID)
x=fits.merge(models[['ModelID','CellLineName','OncotreePrimaryDisease','PatientID']],left_on='depmap_id',right_on='ModelID')
x['V600E']=x.ModelID.isin(pos)
print('fits n',len(x),'models',x.ModelID.nunique(),'all screens',x.screen_id.unique())
print('metrics AUC\n',x.auc.describe(),'R2\n',x.r2.describe(),'IC50\n',x.ic50.describe())
print('IDs',x[['depmap_id','ModelID']].dropna().head().to_string(index=False))
for a,name in [(x,'all'),(x[x.OncotreePrimaryDisease=='Melanoma'],'melanoma')]:
 print(name,'n models',a.ModelID.nunique(),'n screens',a.screen_id.nunique())
 a=a.drop_duplicates(subset=['ModelID','screen_id'])
 print(a.groupby('V600E').auc.agg(['count','mean','median']))
 print('model auc U',mannwhitneyu(a[a.V600E].auc,a[~a.V600E].auc,alternative='less'))
 print('AUC table',a[['ModelID','CellLineName','V600E','auc','ic50','r2','screen_id']].sort_values('auc').to_string(index=False))
# Fit curve data reproducibly at cell collage level
 p=a.groupby('ModelID').agg(auc=('auc','mean'),V600E=('V600E','max'),CellLineName=('CellLineName','first'))
 print('patient-collapsed models',len(p),mannwhitneyu(p[p.V600E].auc,p[~p.V600E].auc,alternative='less'))
x.to_csv('/app/analysis/prism20q2_labeled_curve_summary.csv',index=False)
