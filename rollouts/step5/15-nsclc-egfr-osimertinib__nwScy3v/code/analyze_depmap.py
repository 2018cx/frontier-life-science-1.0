from pathlib import Path
import json, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
warnings.filterwarnings('ignore')

SEED=20261210
rng=np.random.default_rng(SEED)

def read_wide(path, columns=None):
    if columns is None:
        d=pd.read_csv(path,index_col=0)
    else:
        use=['Unnamed: 0']+columns
        d=pd.read_csv(path,usecols=lambda x:x in use,index_col=0)
    d.index=d.index.astype(str)
    return d

def classify_mutations(mut, model_ids):
    m=mut[(mut.ModelID.isin(model_ids)) & (mut.HugoSymbol=='EGFR')].copy()
    m=m[(m.AF.fillna(0)>=0.10) & (m.DP.fillna(0)>=20)].copy()
    def positions(pc):
        return [int(x) for x in re.findall(r'[A-Z](\d+)',str(pc))]
    m['positions']=m.ProteinChange.map(positions)
    m['is_ex19del']=m.apply(lambda r: bool(r.VariantInfo=='inframe_deletion' and any(746<=p<=759 for p in r.positions)),axis=1)
    m['is_L858R']=m.ProteinChange.fillna('').str.contains(r'(^|\.)L858R($|\))',regex=True)
    calls={}
    for mid,g in m.groupby('ModelID'):
        calls[mid]={'ex19del':bool(g.is_ex19del.any()),'L858R':bool(g.is_L858R.any()),
                    'other':bool(len(g)>0),'n_egfr_calls':len(g),
                    'protein_changes':';'.join(sorted(set(g.ProteinChange.dropna().astype(str)))),
                    'max_AF':float(g.AF.max()),'min_DP':int(g.DP.min())}
    return m,calls

def bootstrap_median_diff(a,b,n=10000):
    a=np.asarray(a);b=np.asarray(b);out=np.empty(n)
    for i in range(n):out[i]=np.median(rng.choice(a,len(a),replace=True))-np.median(rng.choice(b,len(b),replace=True))
    return np.quantile(out,[0.025,0.975])

def cliffs_delta(a,b):
    a=np.asarray(a);b=np.asarray(b)
    return float((np.sum(b[:,None]>a[None,:])-np.sum(b[:,None]<a[None,:]))/(len(a)*len(b)))

def repeated_cv(X,y,add_effect=None,n_repeats=30):
    n_splits=min(5,int(np.sum(y)))
    cv=RepeatedStratifiedKFold(n_splits=n_splits,n_repeats=n_repeats,random_state=SEED)
    aucs=[]; coefs=[]
    for tr,te in cv.split(X,y):
        mod=make_pipeline(StandardScaler(),LogisticRegression(C=0.25,max_iter=3000,class_weight='balanced',solver='liblinear'))
        mod.fit(X[tr],y[tr]);p=mod.predict_proba(X[te])[:,1];aucs.append(roc_auc_score(y[te],p))
        coefs.append(mod[-1].coef_[0])
    return {'mean_auc':float(np.mean(aucs)),'sd_auc':float(np.std(aucs,ddof=1)),
            'mean_abs_coef':float(np.mean(np.abs(coefs))),'coef_sd':float(np.mean(np.std(coefs,axis=0)))}

def analyze_release(root, tag, expression_for_pca=True):
    root=Path(root); out=Path('/app/analysis/tables')
    model=pd.read_csv(root/'Model.csv',low_memory=False)
    if 'EngineeredModelDetails' not in model: model['EngineeredModelDetails']=np.nan
    luad=model[(model.OncotreeLineage=='Lung') & model.OncotreeSubtype.fillna('').str.contains('Adenocarcinoma',case=False)].copy()
    wanted_mut=['ModelID','HugoSymbol','ProteinChange','DNAChange','AF','DP','VariantType','VariantInfo','VepImpact','VepSomatic','Rescue','RescueReason','Exon']
    available_mut=pd.read_csv(root/'OmicsSomaticMutations.csv',nrows=0).columns
    mut=pd.read_csv(root/'OmicsSomaticMutations.csv',usecols=[c for c in wanted_mut if c in available_mut],low_memory=False)
    profile_counts=mut.groupby('ModelID').size().rename('n_somatic_calls')
    egfr_calls,calls=classify_mutations(mut,luad.ModelID)
    ge=read_wide(root/'CRISPRGeneEffect.csv')
    egfr_col=[c for c in ge if c.startswith('EGFR (')][0]
    ex=read_wide(root/'OmicsExpressionProteinCodingGenesTPMLogp1.csv')
    cn=read_wide(root/'OmicsCNGene.csv',[c for c in pd.read_csv(root/'OmicsCNGene.csv',nrows=0).columns if c.startswith(('EGFR (','MET (','ERBB2 ('))])
    # Core cohort: screened, profiled, non-engineered LUAD; one model per patient.
    d=luad.set_index('ModelID')[['PatientID','CellLineName','Age','Sex','EngineeredModel','EngineeredModelDetails','OncotreeCode']].join(profile_counts)
    d=d.join(ge[egfr_col].rename('EGFR_effect')).join(ex[[c for c in ex if c.startswith('EGFR (')][0]].rename('EGFR_expr'))
    d=d.join(cn[[c for c in cn if c.startswith('EGFR (')][0]].rename('EGFR_CN'))
    d=d.join(cn[[c for c in cn if c.startswith('MET (')][0]].rename('MET_CN'))
    d=d.join(cn[[c for c in cn if c.startswith('ERBB2 (')][0]].rename('ERBB2_CN'))
    d=d[d.EGFR_effect.notna() & d.n_somatic_calls.notna() & d.EngineeredModel.isna()].copy()
    for mid in d.index:
        c=calls.get(mid,{'ex19del':False,'L858R':False,'other':False,'n_egfr_calls':0,'protein_changes':'','max_AF':np.nan,'min_DP':np.nan})
        for k,v in c.items():d.loc[mid,k]=v
    for col in ['ex19del','L858R','other']:
        d[col]=d[col].astype(bool)
    d['group']=np.select([d.ex19del,d.L858R,d.other,d.EGFR_CN>=2.5],
                         ['ex19del','L858R','other_EGFR_variant','no_EGFR_variant_CN_amp'],default='no_detected_EGFR_variant')
    # If both canonical types occur, label combined rather than arbitrarily prioritizing.
    both=d.ex19del & d.L858R
    d.loc[both,'group']='ex19del_and_L858R'
    d['classic_mut']=d.group.isin(['ex19del','L858R','ex19del_and_L858R'])
    d['primary_WT']=d.group.eq('no_detected_EGFR_variant')
    # Patient-level deduplication: prefer non-engineered (already required), then shorter/less modified name.
    d['name_len']=d.CellLineName.str.len()
    d=d.sort_values(['PatientID','name_len','CellLineName']).drop_duplicates('PatientID').sort_index()
    # Co-mutation indicators from raw calls (not curated driver annotations).
    co_genes=['TP53','STK11','KRAS','KEAP1']
    co=mut[mut.ModelID.isin(d.index) & mut.HugoSymbol.isin(co_genes) & (mut.AF.fillna(0)>=0.10) & (mut.DP.fillna(0)>=20)].copy()
    for gene in co_genes:
        ids=set(co.loc[co.HugoSymbol==gene,'ModelID']);d[gene+'_mut']=d.index.isin(ids).astype(int)
    # KRAS comparator among non-EGFR-variant, non-amplified lines.
    # Expression PCs control for lineage/state; computed only within the analytic cohort.
    pc_cols=[]
    if expression_for_pca:
        ids=d.index[d.EGFR_expr.notna()]
        X=ex.loc[ids].copy()
        X=X.loc[:,X.std(axis=0)>0.05]
        X=(X-X.mean())/X.std(ddof=0)
        pca=__import__('sklearn.decomposition',fromlist=['PCA']).PCA(n_components=min(10,len(ids)-1,X.shape[1]),svd_solver='full',random_state=SEED)
        pcs=pca.fit_transform(X)
        for k in range(pcs.shape[1]):
            name=f'PC{k+1}';d.loc[ids,name]=pcs[:,k];pc_cols.append(name)
        pd.DataFrame({'component':[f'PC{k+1}' for k in range(pcs.shape[1])],'explained_variance_ratio':pca.explained_variance_ratio_}).to_csv(out/f'{tag}_pca_variance.csv',index=False)
    d.to_csv(out/f'{tag}_luad_cohort.csv')
    egfr_calls[egfr_calls.ModelID.isin(d.index)].to_csv(out/f'{tag}_egfr_calls.csv',index=False)
    primary=d[d.classic_mut | d.primary_WT].copy()
    a=primary.loc[primary.classic_mut,'EGFR_effect'].to_numpy();b=primary.loc[primary.primary_WT,'EGFR_effect'].to_numpy()
    nperm=20000;perm=np.empty(nperm)
    obs=np.median(a)-np.median(b)
    pooled=np.r_[a,b]
    for i in range(nperm):
        x=rng.permutation(pooled);perm[i]=np.median(x[:len(a)])-np.median(x[len(a):])
    pperm=float((1+np.sum(np.abs(perm)>=abs(obs)))/(nperm+1))
    mw=stats.mannwhitneyu(a,b,alternative='two-sided')
    group_rows=[]
    for g in ['ex19del','L858R','ex19del_and_L858R','other_EGFR_variant','no_EGFR_variant_CN_amp','no_detected_EGFR_variant']:
        z=d[d.group==g].EGFR_effect
        if len(z):group_rows.append({'group':g,'n':len(z),'median':float(z.median()),'mean':float(z.mean()),'q1':float(z.quantile(.25)),'q3':float(z.quantile(.75)),'n_le_minus_0_5':int((z<=-.5).sum()),'fraction_le_minus_0_5':float((z<=-.5).mean()),'models':';'.join(d.index[d.group==g])})
    pd.DataFrame(group_rows).to_csv(out/f'{tag}_group_stats.csv',index=False)
    # Adjusted model with robust HC3 uncertainty.
    adj=primary.dropna(subset=['EGFR_expr','EGFR_CN','MET_CN','ERBB2_CN']+pc_cols).copy()
    adj['Age']=adj.Age.fillna(adj.Age.median())
    adj['Age_missing']=adj.Age.isna().astype(int)
    adj['log2_EGFR_CN']=np.log2(adj.EGFR_CN.clip(lower=.05));adj['log2_MET_CN']=np.log2(adj.MET_CN.clip(lower=.05));adj['log2_ERBB2_CN']=np.log2(adj.ERBB2_CN.clip(lower=.05))
    formula='EGFR_effect ~ classic_mut + EGFR_expr + log2_EGFR_CN + C(Sex) + '+' + '.join(pc_cols[:3])
    fit=smf.ols(formula,data=adj).fit(cov_type='HC3')
    ci=fit.conf_int().loc['classic_mut[T.True]']
    adjusted={'n':len(adj),'formula':formula,'classic_mut_coef':float(fit.params['classic_mut[T.True]']),'ci_low':float(ci[0]),'ci_high':float(ci[1]),'p':float(fit.pvalues['classic_mut[T.True]']),'r_squared':float(fit.rsquared)}
    # Negative controls from provided common-essential and nonessential gene sets.
    control_root=root if (root/'AchillesCommonEssentialControls.csv').exists() else Path('/app/data/raw/depmap24q4')
    ess=pd.read_csv(control_root/'AchillesCommonEssentialControls.csv').Gene.astype(str).tolist()
    non=pd.read_csv(control_root/'AchillesNonessentialControls.csv').Gene.astype(str).tolist()
    def control_score(genes):
        cols=[g for g in genes if g in ge.columns]
        return ge.loc[primary.index,cols].median(axis=1,skipna=True)
    primary=primary.copy();primary['essential_control']=control_score(ess);primary['nonessential_control']=control_score(non)
    neg=[]
    for col in ['essential_control','nonessential_control']:
        aa=primary.loc[primary.classic_mut,col].dropna();bb=primary.loc[primary.primary_WT,col].dropna()
        neg.append({'control':col,'n_genes_available':len([g for g in (ess if col=='essential_control' else non) if g in ge.columns]),
                    'mutant_median':float(aa.median()),'WT_median':float(bb.median()),'mannwhitney_p':float(stats.mannwhitneyu(aa,bb).pvalue)})
    pd.DataFrame(neg).to_csv(out/f'{tag}_negative_controls.csv',index=False)
    # Out-of-sample prediction with and without EGFR dependency; no expression PCs to avoid unsupervised leakage.
    cvdata=adj.copy()
    base=['EGFR_expr','log2_EGFR_CN','log2_MET_CN','log2_ERBB2_CN','Age','TP53_mut','STK11_mut','KRAS_mut','KEAP1_mut']
    X=cvdata[base].copy();X['male']=(cvdata.Sex=='Male').astype(int)
    y=cvdata.classic_mut.astype(int).to_numpy()
    cvbase=repeated_cv(X.to_numpy(dtype=float),y,n_repeats=30)
    Xfull=np.column_stack([X.to_numpy(dtype=float),cvdata.EGFR_effect.to_numpy(dtype=float)])
    cvfull=repeated_cv(Xfull,y,n_repeats=30)
    cv={'base':cvbase,'full':cvfull,'n':len(cvdata),'n_mutant':int(y.sum()),'delta_auc':cvfull['mean_auc']-cvbase['mean_auc']}
    # Overlap-weight sensitivity using propensity for mutation status.
    prop=make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=3000,class_weight='balanced',solver='liblinear')).fit(X.to_numpy(dtype=float),y)
    ps=prop.predict_proba(X.to_numpy(dtype=float))[:,1];ps=np.clip(ps,.05,.95)
    w=np.where(y==1,1.0,ps/(1-ps));ess_w=float(w.sum()**2/np.sum(w**2))
    yy=cvdata.EGFR_effect.to_numpy();wm=float(np.average(yy[y==1],weights=w[y==1]));ww=float(np.average(yy[y==0],weights=w[y==0]))
    # KRAS comparator among stringent WT-like lines.
    kr=d[d.primary_WT]
    kr_stats={'n_KRAS_mut':int(kr.KRAS_mut.sum()),'n_KRAS_WT':int((1-kr.KRAS_mut).sum()),
              'median_EGFR_effect_KRAS_mut':float(kr.loc[kr.KRAS_mut==1,'EGFR_effect'].median()) if kr.KRAS_mut.sum() else None,
              'median_EGFR_effect_KRAS_WT':float(kr.loc[kr.KRAS_mut==0,'EGFR_effect'].median())}
    sensitivity=[]
    def add_sens(name,frame):
        if frame.classic_mut.sum()==0 or frame.primary_WT.sum()==0:return
        aa=frame.loc[frame.classic_mut,'EGFR_effect'];bb=frame.loc[frame.primary_WT,'EGFR_effect']
        sensitivity.append({'analysis':name,'n_mut':len(aa),'n_WT':len(bb),'median_mut':float(aa.median()),'median_WT':float(bb.median()),'difference':float(aa.median()-bb.median()),'dependency_auc':float(roc_auc_score(np.r_[np.ones(len(aa)),np.zeros(len(bb))],-np.r_[aa,bb]))})
    add_sens('primary',d)
    add_sens('exclude_high_CN_ge_10',d[~((d.classic_mut|d.primary_WT)&(d.EGFR_CN>=10))])
    add_sens('exclude_L858R_T790M_NCI-H1975',d[d.index!='ACH-000587'])
    add_sens('exclude_HCC827',d[d.index!='ACH-000012'])
    add_sens('exclude_NCI-H1666',d[d.index!='ACH-000448'])
    add_sens('WT_including_no_variant_CN_amp',d.assign(primary_WT=d.group.isin(['no_detected_EGFR_variant','no_EGFR_variant_CN_amp'])))
    for mid in d.index[d.classic_mut]:
        add_sens('leave_one_mutant_out_'+mid,d[d.index!=mid])
    pd.DataFrame(sensitivity).to_csv(out/f'{tag}_sensitivity.csv',index=False)
    summary={'release':tag,'n_luad_screened_profiled_nonengineered_patient_level':len(d),'n_primary':len(primary),'n_classic_mut':int(primary.classic_mut.sum()),'n_stringent_WT':int(primary.primary_WT.sum()),
             'group_counts':d.group.value_counts().to_dict(),'median_mut':float(np.median(a)),'median_WT':float(np.median(b)),'median_difference':float(obs),
             'bootstrap_95CI':bootstrap_median_diff(a,b).tolist(),'permutation_p_two_sided':pperm,'mannwhitney_p':float(mw.pvalue),'cliffs_delta':cliffs_delta(a,b),
             'dependency_auc':float(roc_auc_score(np.r_[np.ones(len(a)),np.zeros(len(b))],-np.r_[a,b])),'adjusted':adjusted,'cross_validation':cv,
             'overlap_weighted':{'weighted_mean_mut':wm,'weighted_mean_WT':ww,'difference':wm-ww,'effective_n':ess_w,'ESS_mut':float(w[y==1].sum()**2/np.sum(w[y==1]**2)),'ESS_WT':float(w[y==0].sum()**2/np.sum(w[y==0]**2))},
             'KRAS_comparator':kr_stats,'mutant_models':primary.index[primary.classic_mut].tolist(),'WT_models':primary.index[primary.primary_WT].tolist(),
             'notes':'WT means no detected EGFR variant and EGFR copy number <2.5; absence of a call is not proof of wild-type sequence. Rescue flag not used as an exclusion because raw AF/DP/VariantInfo were retained.'}
    json.dump(summary,open(out/f'{tag}_summary.json','w'),indent=2)
    print(json.dumps(summary,indent=2))
    return summary,d

if __name__=='__main__':
    import sys
    root=sys.argv[1] if len(sys.argv)>1 else '/app/data/raw/depmap24q4'
    tag=sys.argv[2] if len(sys.argv)>2 else 'depmap24q4'
    analyze_release(root,tag)
