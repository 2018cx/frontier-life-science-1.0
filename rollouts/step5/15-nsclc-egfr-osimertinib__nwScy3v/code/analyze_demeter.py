from pathlib import Path
import json,re,warnings
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from analyze_depmap import classify_mutations,read_wide,bootstrap_median_diff,cliffs_delta,repeated_cv
warnings.filterwarnings('ignore')
P=Path('/app/data/raw/depmap24q4');D=Path('/app/data/raw/demeter2');O=Path('/app/analysis/tables');SEED=20261210
rng=np.random.default_rng(SEED)
model=pd.read_csv(P/'Model.csv',low_memory=False)
if 'EngineeredModelDetails' not in model:model['EngineeredModelDetails']=np.nan
luad=model[(model.OncotreeLineage=='Lung')&model.OncotreeSubtype.fillna('').str.contains('Adenocarcinoma',case=False)].copy()
mut=pd.read_csv(P/'OmicsSomaticMutations.csv',usecols=['ModelID','HugoSymbol','ProteinChange','DNAChange','AF','DP','VariantType','VariantInfo','VepImpact','VepSomatic','Rescue','RescueReason','Exon'],low_memory=False)
profile_counts=mut.groupby('ModelID').size().rename('n_somatic_calls')
egfr_calls,calls=classify_mutations(mut,luad.ModelID)
# Map DEMETER CCLE-style columns to DepMap IDs using normalized aliases.
def norm(x):return re.sub('[^A-Z0-9]','',str(x).upper())
alias={}
for _,r in model.iterrows():
 for key in [r.StrippedCellLineName,r.CellLineName,r.CCLEName]:
  if pd.notna(key):alias.setdefault(norm(key),set()).add(r.ModelID)
raw=pd.read_csv(D/'D2_combined_gene_dep_scores.csv',index_col=0)
sd=pd.read_csv(D/'D2_combined_gene_dep_score_SDs.csv',index_col=0)
colmap={c:next(iter(alias[norm(c.split('_')[0])])) for c in raw.columns if norm(c.split('_')[0]) in alias and len(alias[norm(c.split('_')[0])])==1}
rnai=raw.rename(columns=colmap).T
rnai.index=rnai.index.astype(str)
rnai_sd=sd.rename(columns=colmap).T;rnai_sd.index=rnai_sd.index.astype(str)
egfr_col=[c for c in rnai if c.startswith('EGFR (')][0]
ex=read_wide(P/'OmicsExpressionProteinCodingGenesTPMLogp1.csv')
cn=read_wide(P/'OmicsCNGene.csv',[c for c in pd.read_csv(P/'OmicsCNGene.csv',nrows=0).columns if c.startswith(('EGFR (','MET (','ERBB2 ('))])
d=luad.set_index('ModelID')[['PatientID','CellLineName','Age','Sex','EngineeredModel','EngineeredModelDetails','OncotreeCode']].join(profile_counts)
d=d.join(rnai[egfr_col].rename('EGFR_RNAi_effect')).join(rnai_sd[egfr_col].rename('EGFR_RNAi_SD'))
d=d.join(ex[[c for c in ex if c.startswith('EGFR (')][0]].rename('EGFR_expr'))
d=d.join(cn[[c for c in cn if c.startswith('EGFR (')][0]].rename('EGFR_CN'))
d=d.join(cn[[c for c in cn if c.startswith('MET (')][0]].rename('MET_CN')).join(cn[[c for c in cn if c.startswith('ERBB2 (')][0]].rename('ERBB2_CN'))
d=d[d.EGFR_RNAi_effect.notna()&d.n_somatic_calls.notna()&d.EngineeredModel.isna()].copy()
for mid in d.index:
 c=calls.get(mid,{'ex19del':False,'L858R':False,'other':False,'n_egfr_calls':0,'protein_changes':'','max_AF':np.nan,'min_DP':np.nan})
 for k,v in c.items():d.loc[mid,k]=v
for col in ['ex19del','L858R','other']:d[col]=d[col].astype(bool)
d['group']=np.select([d.ex19del,d.L858R,d.other,d.EGFR_CN>=2.5],['ex19del','L858R','other_EGFR_variant','no_EGFR_variant_CN_amp'],default='no_detected_EGFR_variant')
d['classic_mut']=d.group.isin(['ex19del','L858R']);d['primary_WT']=d.group.eq('no_detected_EGFR_variant')
d['name_len']=d.CellLineName.str.len();d=d.sort_values(['PatientID','name_len','CellLineName']).drop_duplicates('PatientID').sort_index()
co=mut[mut.ModelID.isin(d.index)&mut.HugoSymbol.isin(['TP53','STK11','KRAS','KEAP1'])&(mut.AF.fillna(0)>=.1)&(mut.DP.fillna(0)>=20)]
for gene in ['TP53','STK11','KRAS','KEAP1']:d[gene+'_mut']=d.index.isin(set(co.loc[co.HugoSymbol==gene,'ModelID'])).astype(int)
# Expression PCs.
ids=d.index[d.EGFR_expr.notna()];X=ex.loc[ids].copy();X=X.loc[:,X.std(axis=0)>.05];X=(X-X.mean())/X.std(ddof=0)
pca=__import__('sklearn.decomposition',fromlist=['PCA']).PCA(n_components=10,svd_solver='full',random_state=SEED);pcs=pca.fit_transform(X)
pc_cols=[]
for k in range(10):d.loc[ids,f'PC{k+1}']=pcs[:,k];pc_cols.append(f'PC{k+1}')
d['log2_EGFR_CN']=np.log2(d.EGFR_CN.clip(lower=.05));d['log2_MET_CN']=np.log2(d.MET_CN.clip(lower=.05));d['log2_ERBB2_CN']=np.log2(d.ERBB2_CN.clip(lower=.05))
d.to_csv(O/'demeter2_luad_cohort.csv');egfr_calls[egfr_calls.ModelID.isin(d.index)].to_csv(O/'demeter2_egfr_calls.csv',index=False)
primary=d[d.classic_mut|d.primary_WT].copy();a=primary.loc[primary.classic_mut,'EGFR_RNAi_effect'].to_numpy();b=primary.loc[primary.primary_WT,'EGFR_RNAi_effect'].to_numpy()
obs=np.median(a)-np.median(b);pool=np.r_[a,b];perm=np.empty(20000)
for i in range(20000):
 x=rng.permutation(pool);perm[i]=np.median(x[:len(a)])-np.median(x[len(a):])
group_rows=[]
for g in ['ex19del','L858R','other_EGFR_variant','no_EGFR_variant_CN_amp','no_detected_EGFR_variant']:
 z=d[d.group==g]
 if len(z):group_rows.append({'group':g,'n':len(z),'median':float(z.EGFR_RNAi_effect.median()),'q1':float(z.EGFR_RNAi_effect.quantile(.25)),'q3':float(z.EGFR_RNAi_effect.quantile(.75)),'median_SD':float(z.EGFR_RNAi_SD.median()),'n_score_le_minus_0_5':int((z.EGFR_RNAi_effect<=-.5).sum()),'models':';'.join(z.index)})
pd.DataFrame(group_rows).to_csv(O/'demeter2_group_stats.csv',index=False)
adj=primary.dropna(subset=['EGFR_expr','EGFR_CN','MET_CN','ERBB2_CN','PC1','PC2','PC3']).copy();adj['Age']=adj.Age.fillna(adj.Age.median())
fit=smf.ols('EGFR_RNAi_effect ~ classic_mut + EGFR_expr + log2_EGFR_CN + C(Sex) + PC1 + PC2 + PC3',data=adj).fit(cov_type='HC3');ci=fit.conf_int().loc['classic_mut[T.True]']
# Hart controls.
pos=pd.read_csv(D/'Hart-pos-controls.csv');neg=pd.read_csv(D/'Hart-neg-controls.csv')
def cols(df):return [f'{r.Gene_Symbol} ({int(r.Gene_ID)})' for _,r in df.iterrows() if f'{r.Gene_Symbol} ({int(r.Gene_ID)})' in rnai.columns]
primary['positive_control']=rnai.loc[primary.index,cols(pos)].median(axis=1);primary['negative_control']=rnai.loc[primary.index,cols(neg)].median(axis=1)
controls=[]
for col,df in [('positive_control',pos),('negative_control',neg)]:
 aa=primary.loc[primary.classic_mut,col];bb=primary.loc[primary.primary_WT,col]
 controls.append({'control':col,'n_genes':len(cols(df)),'mutant_median':float(aa.median()),'WT_median':float(bb.median()),'mannwhitney_p':float(stats.mannwhitneyu(aa,bb).pvalue)})
pd.DataFrame(controls).to_csv(O/'demeter2_negative_controls.csv',index=False)
# Cross-validated prediction.
cvdata=adj.copy();base=['EGFR_expr','log2_EGFR_CN','log2_MET_CN','log2_ERBB2_CN','TP53_mut','STK11_mut','KRAS_mut','KEAP1_mut'];Xcv=cvdata[base].copy();Xcv['male']=(cvdata.Sex=='Male').astype(int);y=cvdata.classic_mut.astype(int).to_numpy()
cvbase=repeated_cv(Xcv.to_numpy(float),y,30);cvfull=repeated_cv(np.column_stack([Xcv.to_numpy(float),cvdata.EGFR_RNAi_effect]),y,30)
# Overlap weights.
prop=make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=3000,class_weight='balanced',solver='liblinear')).fit(Xcv.to_numpy(float),y);ps=np.clip(prop.predict_proba(Xcv.to_numpy(float))[:,1],.05,.95);w=np.where(y==1,1,ps/(1-ps));yy=cvdata.EGFR_RNAi_effect.to_numpy()
# Sensitivities.
sens=[]
def add(name,frame):
 aa=frame.loc[frame.classic_mut,'EGFR_RNAi_effect'];bb=frame.loc[frame.primary_WT,'EGFR_RNAi_effect']
 sens.append({'analysis':name,'n_mut':len(aa),'n_WT':len(bb),'median_mut':float(aa.median()),'median_WT':float(bb.median()),'difference':float(aa.median()-bb.median()),'dependency_auc':float(roc_auc_score(np.r_[np.ones(len(aa)),np.zeros(len(bb))],-np.r_[aa,bb]))})
add('primary',d)
for mid in d.index[d.classic_mut]:add('leave_one_mutant_out_'+mid,d[d.index!=mid])
add('exclude_HCC827_high_CN',d[d.index!='ACH-000012']);add('exclude_NCI-H1666',d[d.index!='ACH-000448']);add('WT_including_no_variant_CN_amp',d.assign(primary_WT=d.group.isin(['no_detected_EGFR_variant','no_EGFR_variant_CN_amp'])))
pd.DataFrame(sens).to_csv(O/'demeter2_sensitivity.csv',index=False)
# Cross-modality concordance on overlapping 24Q4 CRISPR cohort.
cross=d.join(pd.read_csv(O/'avana_egfr_model_summary.csv',index_col=0)[['median_EGFR_guide_LFC','EGFR_effect']],how='inner')
conc={'n_overlap':len(cross),'spearman_RNAi_vs_CRISPR_guide_LFC':float(stats.spearmanr(cross.EGFR_RNAi_effect,cross.median_EGFR_guide_LFC).statistic),'spearman_RNAi_vs_Chronos':float(stats.spearmanr(cross.EGFR_RNAi_effect,cross.EGFR_effect).statistic),'pearson_RNAi_vs_CRISPR_guide_LFC':float(stats.pearsonr(cross.EGFR_RNAi_effect,cross.median_EGFR_guide_LFC).statistic)}
summary={'n_luad_RNAi_profiled_nonengineered_patient_level':len(d),'n_primary':len(primary),'n_classic_mut':len(a),'n_stringent_WT':len(b),'group_counts':d.group.value_counts().to_dict(),'median_mut':float(np.median(a)),'median_WT':float(np.median(b)),'median_difference':float(obs),'bootstrap_95CI':bootstrap_median_diff(a,b).tolist(),'permutation_p':float((1+np.sum(np.abs(perm)>=abs(obs)))/20001),'mannwhitney_p':float(stats.mannwhitneyu(a,b).pvalue),'dependency_auc':float(roc_auc_score(np.r_[np.ones(len(a)),np.zeros(len(b))],-np.r_[a,b])),'cliffs_delta':cliffs_delta(a,b),'adjusted':{'n':len(adj),'coef':float(fit.params['classic_mut[T.True]']),'ci_low':float(ci[0]),'ci_high':float(ci[1]),'p':float(fit.pvalues['classic_mut[T.True]'])},'cross_validation':{'base':cvbase,'full':cvfull,'n':len(cvdata),'n_mutant':int(y.sum())},'overlap_weighted':{'mut':float(np.average(yy[y==1],weights=w[y==1])),'WT':float(np.average(yy[y==0],weights=w[y==0])),'ESS':float(w.sum()**2/np.sum(w**2))},'cross_modality':conc,'mutant_models':primary.index[primary.classic_mut].tolist(),'notes':'DEMETER2 combined RNAi dependency scores; lower scores indicate stronger dependency. Mutation/CN/expression covariates are from DepMap 24Q4.'}
json.dump(summary,open(O/'demeter2_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2));print(pd.DataFrame(sens).to_string(index=False));print(pd.DataFrame(controls).to_string(index=False))
