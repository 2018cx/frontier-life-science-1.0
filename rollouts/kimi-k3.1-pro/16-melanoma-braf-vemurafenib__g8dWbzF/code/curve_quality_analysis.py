import pandas as pd
from scipy.stats import mannwhitneyu
x=pd.read_csv('/app/analysis/prism20q2_labeled_curve_summary.csv')
models=pd.read_csv('/app/data/depmap_Model.csv').set_index('ModelID')
y=pd.read_csv('/app/analysis/depmap_braf_effect_annotated.csv').set_index('ModelID')[['CellLineName','BRAF']]
x=x.set_index('ModelID').join(y,rsuffix='_dependent')
print('curves missing BRAF',x.BRAF.isna().sum());print('genotype mismatches',sum(x.V600E_x != x.V600E_y))
for a,desc in [(x[x.screen_id=='MTS010'],'MTS010 all'),(x[(x.screen_id=='MTS010')&(x.r2>.7)],'MTS010 r2>.7'),(x[(x.screen_id=='HTS002')&(x.r2>.7)],'HTS002 r2>.7')]:
 skin=a[a.OncotreePrimaryDisease=='Melanoma']
 p=skin.groupby('PatientID').agg(auc=('auc','mean'),V600E=('V600E_x','max'))
 print(desc,'melanoma models',skin.groupby('V600E_x').auc.agg(['count','mean','median']).to_string())
 print('models',mannwhitneyu(skin[skin.V600E_x].auc,skin[~skin.V600E_x].auc,alternative='less') if skin.V600E_x.nunique()==2 else '')
 print('patients',p.groupby('V600E').auc.agg(['count','mean','median']).to_string(),mannwhitneyu(p[p.V600E].auc,p[~p.V600E].auc,alternative='less') if p.V600E.nunique()==2 else '')
 a=skin.dropna(subset=['V600E_x','auc'])
 from scipy.stats import spearmanr
 print('pharmacogenomic Spearman',len(a),spearmanr(a.auc,a.BRAF))
print('IC50 MTS median',x[(x.screen_id=='MTS010')&x.V600E_x].ic50.median(),x[(x.screen_id=='MTS010')&~x.V600E_x].ic50.median(),'N',len(x[(x.screen_id=='MTS010')&x.ic50.notna()&x.V600E_x]),len(x[(x.screen_id=='MTS010')&x.ic50.notna()&~x.V600E_x]))
print('report quantile lowest AUC top 30 has mutation',x[x.screen_id=='MTS010'].sort_values('auc').head(30).V600E_x.value_counts().to_dict())
