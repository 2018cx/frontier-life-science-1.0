from pathlib import Path
import json,re,warnings
import numpy as np,pandas as pd
from scipy import stats,optimize
import statsmodels.formula.api as smf
from sklearn.metrics import roc_auc_score
from analyze_depmap import classify_mutations,read_wide,bootstrap_median_diff
warnings.filterwarnings('ignore')
P=Path('/app/data/raw/depmap24q4');R=Path('/app/data/raw/prism19q4');O=Path('/app/analysis/tables');SEED=20261210
rng=np.random.default_rng(SEED)
# Read only identity/dose/screen fields; curated target/MOA fields are deliberately excluded.
meta_cols=['column_name','broad_id','dose','screen_id','compound_plate','name']
sec_meta=pd.read_csv(R/'secondary-screen-replicate-collapsed-treatment-info.csv',usecols=meta_cols,low_memory=False)
pri_cols=pd.read_csv(R/'primary-screen-replicate-collapsed-treatment-info.csv',nrows=0).columns
pri_meta=pd.read_csv(R/'primary-screen-replicate-collapsed-treatment-info.csv',usecols=[c for c in meta_cols if c in pri_cols],low_memory=False)
osm_sec=sec_meta[sec_meta.name.astype(str).str.lower().eq('osimertinib')].copy()
osm_pri=pri_meta[pri_meta.name.astype(str).str.lower().eq('osimertinib')].copy()
print('osimertinib secondary profiles',len(osm_sec),'screens',osm_sec.screen_id.value_counts().to_dict(),'primary',len(osm_pri),flush=True)
sec=pd.read_csv(R/'secondary-screen-replicate-collapsed-logfold-change.csv',index_col=0,usecols=['Unnamed: 0']+osm_sec.column_name.tolist())
pri=pd.read_csv(R/'primary-screen-replicate-collapsed-logfold-change.csv',index_col=0,usecols=['Unnamed: 0']+osm_pri.column_name.tolist())
cell=pd.read_csv(R/'secondary-screen-cell-line-info.csv')
cell=cell[cell.passed_str_profiling.fillna(False)&cell.depmap_id.notna()].copy()
# Map row names to validated DepMap IDs and collapse duplicates.
rowmap=dict(zip(cell.row_name,cell.depmap_id));sec.index=sec.index.map(rowmap);pri.index=pri.index.map(rowmap)
sec=sec[sec.index.notna()];pri=pri[pri.index.notna()];sec=sec.groupby(level=0).median();pri=pri.groupby(level=0).median()
long=[]
for _,r in osm_sec.iterrows():
 z=sec[r.column_name].rename('LFC').reset_index();z.columns=['ModelID','LFC'];z['dose_uM']=float(r.dose);z['screen_id']=r.screen_id;z['column_name']=r.column_name;long.append(z)
long=pd.concat(long,ignore_index=True);long.to_csv(O/'prism_osimertinib_dose_lfc_long.csv',index=False)

def fit_ec50(dose,lfc):
    dose=np.asarray(dose,float);lfc=np.asarray(lfc,float);ok=np.isfinite(dose)&np.isfinite(lfc);dose=dose[ok];lfc=lfc[ok]
    if len(dose)<6:return np.nan,'fewer_than_6_doses'
    order=np.argsort(dose);dose=dose[order];lfc=lfc[order]
    if lfc[-1]>-.2:return np.nan,'high_dose_not_inhibited'
    if lfc[0]<-.5:return np.nan,'low_dose_already_inhibited'
    x=np.log10(dose)
    def fun(p):
        bottom,logec50,hill=p
        return bottom+(-bottom)/(1+10**(hill*(x-logec50)))-lfc
    p0=[min(-1,lfc.min()),np.median(x),1.0]
    res=optimize.least_squares(fun,p0,bounds=([-12,-6,.1],[.5,2,5]),loss='soft_l1',max_nfev=5000)
    bottom,logec50,hill=res.x;ec50=10**logec50
    if ec50<=dose.min() or ec50>=dose.max():return np.nan,'EC50_at_boundary'
    return float(ec50),'quantified'

metrics=[]
for (mid,screen),g in long.groupby(['ModelID','screen_id']):
    g=g.dropna(subset=['LFC']).sort_values('dose_uM')
    if len(g)<6:continue
    x=np.log10(g.dose_uM.to_numpy());y=g.LFC.to_numpy();auc=float(np.trapz(y,x)/(x.max()-x.min()))
    ec50,status=fit_ec50(g.dose_uM,y)
    metrics.append({'ModelID':mid,'screen_id':screen,'n_doses':len(g),'AUC_log2LFC':auc,'mean_log2LFC':float(y.mean()),'LFC_2_5uM':float(g.loc[np.isclose(g.dose_uM,2.5),'LFC'].iloc[0]) if np.isclose(g.dose_uM,2.5).any() else np.nan,'LFC_10uM':float(g.loc[np.isclose(g.dose_uM,10),'LFC'].iloc[0]) if np.isclose(g.dose_uM,10).any() else np.nan,'EC50_uM':ec50,'EC50_status':status,'log10_EC50':np.log10(ec50) if np.isfinite(ec50) else np.nan})
metrics=pd.DataFrame(metrics);metrics.to_csv(O/'prism_osimertinib_curve_metrics_long.csv',index=False)
wide=metrics.pivot(index='ModelID',columns='screen_id',values=['AUC_log2LFC','EC50_uM','log10_EC50','LFC_2_5uM','LFC_10uM','n_doses'])
wide.columns=['_'.join(c) for c in wide.columns];wide=wide.reset_index()
# Primary HTS 2.5 uM value.
pri_osm=osm_pri.column_name.iloc[0];wide['primary_HTS_LFC_2_5uM']=wide.ModelID.map(pri[pri_osm])
# Cohort construction from 24Q4 raw metadata.
model=pd.read_csv(P/'Model.csv',low_memory=False)
if 'EngineeredModelDetails' not in model:model['EngineeredModelDetails']=np.nan
luad=model[(model.OncotreeLineage=='Lung')&model.OncotreeSubtype.fillna('').str.contains('Adenocarcinoma',case=False)].copy()
mut=pd.read_csv(P/'OmicsSomaticMutations.csv',usecols=['ModelID','HugoSymbol','ProteinChange','DNAChange','AF','DP','VariantType','VariantInfo','VepImpact','VepSomatic','Rescue','RescueReason','Exon'],low_memory=False)
counts=mut.groupby('ModelID').size().rename('n_somatic_calls');egfr_calls,calls=classify_mutations(mut,luad.ModelID)
ex=read_wide(P/'OmicsExpressionProteinCodingGenesTPMLogp1.csv');cn=read_wide(P/'OmicsCNGene.csv',[c for c in pd.read_csv(P/'OmicsCNGene.csv',nrows=0).columns if c.startswith(('EGFR (','MET (','ERBB2 ('))])
d=luad.set_index('ModelID')[['PatientID','CellLineName','Age','Sex','EngineeredModel','EngineeredModelDetails']].join(counts)
d=d.join(wide.set_index('ModelID'))
d=d.join(ex[[c for c in ex if c.startswith('EGFR (')][0]].rename('EGFR_expr')).join(cn[[c for c in cn if c.startswith('EGFR (')][0]].rename('EGFR_CN')).join(cn[[c for c in cn if c.startswith('MET (')][0]].rename('MET_CN')).join(cn[[c for c in cn if c.startswith('ERBB2 (')][0]].rename('ERBB2_CN'))
d=d[d.AUC_log2LFC_MTS010.notna()&d.n_somatic_calls.notna()&d.EngineeredModel.isna()].copy()
for mid in d.index:
 c=calls.get(mid,{'ex19del':False,'L858R':False,'other':False,'n_egfr_calls':0,'protein_changes':'','max_AF':np.nan,'min_DP':np.nan})
 for k,v in c.items():d.loc[mid,k]=v
for col in ['ex19del','L858R','other']:d[col]=d[col].astype(bool)
d['group']=np.select([d.ex19del,d.L858R,d.other,d.EGFR_CN>=2.5],['ex19del','L858R','other_EGFR_variant','no_EGFR_variant_CN_amp'],default='no_detected_EGFR_variant')
d['classic_mut']=d.group.isin(['ex19del','L858R']);d['primary_WT']=d.group.eq('no_detected_EGFR_variant');d['name_len']=d.CellLineName.str.len();d=d.sort_values(['PatientID','name_len','CellLineName']).drop_duplicates('PatientID').sort_index()
co=mut[mut.ModelID.isin(d.index)&mut.HugoSymbol.isin(['TP53','STK11','KRAS','KEAP1'])&(mut.AF.fillna(0)>=.1)&(mut.DP.fillna(0)>=20)]
for gene in ['TP53','STK11','KRAS','KEAP1']:d[gene+'_mut']=d.index.isin(set(co.loc[co.HugoSymbol==gene,'ModelID'])).astype(int)
ids=d.index[d.EGFR_expr.notna()];X=ex.loc[ids].copy();X=X.loc[:,X.std(axis=0)>.05];X=(X-X.mean())/X.std(ddof=0);pca=__import__('sklearn.decomposition',fromlist=['PCA']).PCA(n_components=10,svd_solver='full',random_state=SEED);pcs=pca.fit_transform(X)
for k in range(10):d.loc[ids,f'PC{k+1}']=pcs[:,k]
d['log2_EGFR_CN']=np.log2(d.EGFR_CN.clip(lower=.05));d['log2_MET_CN']=np.log2(d.MET_CN.clip(lower=.05));d['log2_ERBB2_CN']=np.log2(d.ERBB2_CN.clip(lower=.05));d.to_csv(O/'prism_osimertinib_luad_cohort.csv')
# Plate-matched controls come from the raw secondary-screen matrix because the
# collapsed treatment matrix omits control profiles. Select only by screen,
# perturbation_type, name, and dose; do not use curated target/MOA fields.
raw_meta=pd.read_csv(R/'secondary-screen-replicate-treatment-info.csv',usecols=['column_name','name','perturbation_type','dose','screen_id'],low_memory=False)
control_specs=[('MTS010','DMSO','vehicle_control',None),('MTS010','bortezomib','positive_control',(10,25))]
control_cols=[]
for screen,label,ptype,dose_range in control_specs:
 z=raw_meta[raw_meta.screen_id.eq(screen)&raw_meta.perturbation_type.eq(ptype)].copy()
 if label!='DMSO':z=z[z.name.astype(str).str.lower().eq(label.lower())]
 if dose_range:z=z[z.dose.between(*dose_range)]
 control_cols.extend(z.column_name.tolist())
raw_header=set(pd.read_csv(R/'secondary-screen-logfold-change.csv',nrows=0).columns)
control_cols=[c for c in control_cols if c in raw_header]
raw_controls=pd.read_csv(R/'secondary-screen-logfold-change.csv',index_col=0,usecols=['Unnamed: 0']+sorted(set(control_cols)))
raw_controls.index=raw_controls.index.map(rowmap)
raw_controls=raw_controls[raw_controls.index.notna()].groupby(level=0).median()
control_rows=[];control={}
for screen,label,ptype,dose_range in control_specs:
 z=raw_meta[raw_meta.screen_id.eq(screen)&raw_meta.perturbation_type.eq(ptype)].copy()
 if label!='DMSO':z=z[z.name.astype(str).str.lower().eq(label.lower())]
 if dose_range:z=z[z.dose.between(*dose_range)]
 available=[c for c in z.column_name if c in raw_controls.columns]
 per_cell=raw_controls[available].median(axis=1).reindex(d.index).dropna()
 item={'n_requested_profiles':len(z),'n_profiles':len(available),'n_cells':len(per_cell),'median_log2LFC':float(per_cell.median()),'q25_log2LFC':float(per_cell.quantile(.25)),'q75_log2LFC':float(per_cell.quantile(.75)),'fraction_le_minus_1':float((per_cell<=-1).mean()),'median_classic_mut_log2LFC':float(per_cell.reindex(d.index[d.classic_mut]).median()),'median_stringent_WT_log2LFC':float(per_cell.reindex(d.index[d.primary_WT]).median())}
 control[screen+'_'+label]=item
 for mid,val in per_cell.items():
  control_rows.append({'ModelID':mid,'screen_id':screen,'control':label,'n_profiles':len(available),'log2LFC':val})
control['note']='DMSO profiles are vehicle controls and should be centered near zero in log-fold-change data; bortezomib is the plate positive control. Per-cell values are medians across matched control wells.'
pd.DataFrame(control_rows).to_csv(O/'prism_osimertinib_controls_long.csv',index=False)
json.dump(control,open(O/'prism_osimertinib_positive_control.json','w'),indent=2)
# Primary group statistics on MTS010 AUC.
primary=d[d.classic_mut|d.primary_WT].copy();a=primary.loc[primary.classic_mut,'AUC_log2LFC_MTS010'].to_numpy();b=primary.loc[primary.primary_WT,'AUC_log2LFC_MTS010'].to_numpy();obs=np.median(a)-np.median(b);pool=np.r_[a,b];perm=np.empty(20000)
for i in range(20000):
 x=rng.permutation(pool);perm[i]=np.median(x[:len(a)])-np.median(x[len(a):])
adj=primary.dropna(subset=['EGFR_expr','EGFR_CN','MET_CN','ERBB2_CN','PC1','PC2','PC3']).copy();fit=smf.ols('AUC_log2LFC_MTS010 ~ classic_mut + EGFR_expr + log2_EGFR_CN + C(Sex) + PC1 + PC2 + PC3',data=adj).fit(cov_type='HC3');ci=fit.conf_int().loc['classic_mut[T.True]']
# EC50 among quantifiable curves.
ec=primary.dropna(subset=['log10_EC50_MTS010']);ea=ec.loc[ec.classic_mut,'log10_EC50_MTS010'];eb=ec.loc[ec.primary_WT,'log10_EC50_MTS010']
# Group table.
groups=[]
for g in ['ex19del','L858R','other_EGFR_variant','no_EGFR_variant_CN_amp','no_detected_EGFR_variant']:
 z=d[d.group==g]
 if len(z):groups.append({'group':g,'n':len(z),'median_AUC':float(z.AUC_log2LFC_MTS010.median()),'q1_AUC':float(z.AUC_log2LFC_MTS010.quantile(.25)),'q3_AUC':float(z.AUC_log2LFC_MTS010.quantile(.75)),'n_EC50_quantified':int(z.EC50_uM_MTS010.notna().sum()),'median_EC50_uM':float(z.EC50_uM_MTS010.median()) if z.EC50_uM_MTS010.notna().any() else np.nan,'models':';'.join(z.index)})
pd.DataFrame(groups).to_csv(O/'prism_osimertinib_group_stats.csv',index=False)
# Sensitivity analyses.
sens=[]
def add(name,frame,col):
 aa=frame.loc[frame.classic_mut,col].dropna();bb=frame.loc[frame.primary_WT,col].dropna()
 if len(aa) and len(bb):sens.append({'analysis':name,'metric':col,'n_mut':len(aa),'n_WT':len(bb),'median_mut':float(aa.median()),'median_WT':float(bb.median()),'difference':float(aa.median()-bb.median()),'auc':float(roc_auc_score(np.r_[np.ones(len(aa)),np.zeros(len(bb))],-np.r_[aa,bb]))})
add('primary_MTS010_AUC',d,'AUC_log2LFC_MTS010');add('HTS002_AUC',d,'AUC_log2LFC_HTS002');add('MTS010_LFC_2.5uM',d,'LFC_2_5uM_MTS010');add('HTS002_LFC_2.5uM',d,'LFC_2_5uM_HTS002');add('primary_HTS_LFC_2.5uM',d,'primary_HTS_LFC_2_5uM')
for mid in d.index[d.classic_mut]:add('leave_one_mutant_out_'+mid,d[d.index!=mid],'AUC_log2LFC_MTS010')
add('exclude_HCC827_high_CN',d[d.index!='ACH-000012'],'AUC_log2LFC_MTS010');add('exclude_NCI-H1666',d[d.index!='ACH-000448'],'AUC_log2LFC_MTS010')
pd.DataFrame(sens).to_csv(O/'prism_osimertinib_sensitivity.csv',index=False)
# Cross-screen and cross-modality convergence.
both=d.dropna(subset=['AUC_log2LFC_MTS010','AUC_log2LFC_HTS002']);cross={'n_MTS010_HTS002':len(both),'spearman_AUC_between_screens':float(stats.spearmanr(both.AUC_log2LFC_MTS010,both.AUC_log2LFC_HTS002).statistic),'pearson_AUC_between_screens':float(stats.pearsonr(both.AUC_log2LFC_MTS010,both.AUC_log2LFC_HTS002).statistic)}
crossd=d.join(pd.read_csv(O/'avana_egfr_model_summary.csv',index_col=0)[['median_EGFR_guide_LFC']],how='inner').join(pd.read_csv(O/'demeter2_luad_cohort.csv',index_col=0)[['EGFR_RNAi_effect']],how='inner',rsuffix='_rnai')
if len(crossd):
 cross['n_cross_modality']=len(crossd);cross['spearman_drug_AUC_vs_CRISPR_guide_LFC']=float(stats.spearmanr(crossd.AUC_log2LFC_MTS010,crossd.median_EGFR_guide_LFC).statistic);cross['spearman_drug_AUC_vs_RNAi_effect']=float(stats.spearmanr(crossd.AUC_log2LFC_MTS010,crossd.EGFR_RNAi_effect).statistic)
summary={'n_luad_curve_profiled_nonengineered_patient_level':len(d),'n_primary':len(primary),'n_classic_mut':len(a),'n_stringent_WT':len(b),'group_counts':d.group.value_counts().to_dict(),'median_mut_AUC':float(np.median(a)),'median_WT_AUC':float(np.median(b)),'median_difference_AUC':float(obs),'bootstrap_95CI':bootstrap_median_diff(a,b).tolist(),'permutation_p':float((1+np.sum(np.abs(perm)>=abs(obs)))/20001),'mannwhitney_p':float(stats.mannwhitneyu(a,b).pvalue),'dependency_auc':float(roc_auc_score(np.r_[np.ones(len(a)),np.zeros(len(b))],-np.r_[a,b])),'adjusted':{'n':len(adj),'coef':float(fit.params['classic_mut[T.True]']),'ci_low':float(ci[0]),'ci_high':float(ci[1]),'p':float(fit.pvalues['classic_mut[T.True]'])},'EC50':{'n_mut_quantified':len(ea),'n_WT_quantified':len(eb),'median_mut_uM':float(10**ea.median()) if len(ea) else None,'median_WT_uM':float(10**eb.median()) if len(eb) else None,'mannwhitney_p':float(stats.mannwhitneyu(ea,eb).pvalue) if len(ea) and len(eb) else None},'positive_control':control,'convergence':cross,'mutant_models':primary.index[primary.classic_mut].tolist(),'notes':'AUC_log2LFC is trapezoidal mean log2 LFC across the eight-dose 0.00061034-10 uM MTS010 series; more negative means greater growth inhibition. This is a cellular viability perturbation, not a direct binding or purified-enzyme selectivity measurement.'}
json.dump(summary,open(O/'prism_osimertinib_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2));print(pd.DataFrame(sens).to_string(index=False));print(pd.DataFrame(groups).to_string(index=False))
