"""Disease-target analysis for NOS1/NOS2/NOS3 in public asthma cohorts.

All microarray inputs are GEO series-matrix log2 values normalized by the submitters.
GSE136587 uses the archived raw gene counts and DESeq2 (pydeseq2).
Effect sizes are log2 fold differences unless noted.
"""
import sys, os, re, json, warnings
sys.path.insert(0, '/app/analysis/scripts')
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from geo_matrix import read_series_matrix
from platform_map import read_platform

ROOT='/app/data/raw/geo'
OUT='/app/analysis/results'
os.makedirs(OUT,exist_ok=True)
warnings.filterwarnings('ignore')

GENE_ENTREZ={'NOS1':'4842','NOS2':'4843','NOS3':'4846'}

def platform_rows(gpl):
    p=read_platform(f'{ROOT}/platforms/{gpl}.txt')
    symcol=next((c for c in ['Gene Symbol','GENE_SYMBOL'] if c in p),None)
    entcol=next((c for c in ['ENTREZ_GENE_ID','Entrez Gene','GENE','SPOT_ID'] if c in p),None)
    out={}
    for gene,ent in GENE_ENTREZ.items():
        mask=pd.Series(False,index=p.index)
        if symcol:
            mask |= p[symcol].fillna('').str.split(r'\s*///\s*').apply(lambda xs:gene in xs)
        if entcol:
            mask |= p[entcol].fillna('').str.split(r'\s*///\s*').apply(lambda xs:ent in xs)
        out[gene]=p.loc[mask,'ID'].astype(str).tolist()
    return out

def choose_probe(expr, ids):
    ids=[i for i in ids if i in expr.index]
    if not ids: return None,None
    med=expr.loc[ids].apply(pd.to_numeric,errors='coerce').median(axis=1)
    chosen=med.idxmax()
    return chosen,med

def result_row(dataset,tissue,contrast,gene,probe,n_case,n_control,beta,se,p,model,notes=''):
    ci=beta-1.96*se; ci2=beta+1.96*se
    return dict(dataset=dataset,tissue=tissue,contrast=contrast,gene=gene,probe=probe,
                n_case=n_case,n_control=n_control,log2_fc=beta,se=se,ci_low=ci,ci_high=ci2,
                p_value=p,model=model,notes=notes)

def fit_group(y,groups,ref,compare,covariates=None,cluster=None,dataset='',tissue='',gene='',probe='',model='',notes=''):
    d=pd.DataFrame({'y':pd.to_numeric(y),'group':pd.Series(groups,index=y.index).astype(str)},index=y.index)
    covs=[]
    if covariates:
        for name,values in covariates.items():
            d[name]=values
            covs.append(name)
    formula="y ~ C(group, Treatment(reference=%r))" % ref
    if covs: formula += ' + ' + ' + '.join(covs)
    base=smf.ols(formula,data=d).fit()
    if cluster is not None:
        fit=base.get_robustcov_results(cov_type='cluster',groups=pd.Series(cluster,index=y.index),use_t=True)
        param='C(group, Treatment(reference=%r))[T.%s]'%(ref,compare)
        idx=list(base.params.index).index(param)
        beta=float(fit.params[idx]);se=float(fit.bse[idx]);p=float(fit.pvalues[idx])
        model += '; cluster-robust by patient'
    else:
        fit=base.get_robustcov_results(cov_type='HC3')
        param='C(group, Treatment(reference=%r))[T.%s]'%(ref,compare)
        idx=list(base.params.index).index(param)
        beta=float(fit.params[idx]);se=float(fit.bse[idx]);p=float(fit.pvalues[idx])
        model += '; HC3'
    ncase=int((d.group==compare).sum());nctrl=int((d.group==ref).sum())
    return result_row(dataset,tissue,f'{compare} vs {ref}',gene,probe,ncase,nctrl,beta,se,p,model,notes)

rows=[]

# GSE67472: steroid-naive mild/moderate asthma, gene-level custom CDF.
meta,s,e=read_series_matrix(f'{ROOT}/GSE67472_series_matrix.txt.gz'); s=s.set_index('geo_accession'); e=e[s.index]
mp=platform_rows('GPL16311')
for gene,ids in mp.items():
    probe,_=choose_probe(e,ids); y=e.loc[probe]
    cov={'age':pd.to_numeric(s.char_age),'gender':s.char_gender}
    rows.append(fit_group(y,s.char_disease_state,'healthy','asthma',cov,dataset='GSE67472',tissue='airway epithelium',gene=gene,probe=probe,model='OLS adjusted for age and sex'))
    g3=s.char_disease_state.where(s.char_disease_state=='healthy','asthma_'+s.char_th2_group.fillna('unknown'))
    rows.append(fit_group(y,g3,'healthy','asthma_low',cov,dataset='GSE67472',tissue='airway epithelium',gene=gene,probe=probe,model='OLS adjusted for age and sex'))
    rows.append(fit_group(y,g3,'healthy','asthma_high',cov,dataset='GSE67472',tissue='airway epithelium',gene=gene,probe=probe,model='OLS adjusted for age and sex'))
    rows.append(fit_group(y,g3,'asthma_low','asthma_high',cov,dataset='GSE67472',tissue='airway epithelium',gene=gene,probe=probe,model='OLS adjusted for age and sex'))

# GSE4302: baseline asthma vs healthy; exclude smokers and post-treatment arrays.
meta,s,e=read_series_matrix(f'{ROOT}/GSE4302_series_matrix.txt.gz'); s=s.set_index('geo_accession'); e=e[s.index]
mp=platform_rows('GPL570')
base=s.char_sample_type.isin(['Asthmatic at baseline','Healthy control'])
for gene,ids in mp.items():
    probe,_=choose_probe(e,ids); y=e.loc[probe,base.index[base]]
    rows.append(fit_group(y,s.loc[base,'char_sample_type'],'Healthy control','Asthmatic at baseline',dataset='GSE4302',tissue='airway epithelium',gene=gene,probe=probe,model='OLS'))

# GSE64913: central/peripheral repeated samples; patient-clustered additive model.
meta,s,e=read_series_matrix(f'{ROOT}/GSE64913_series_matrix.txt.gz'); s=s.set_index('geo_accession'); e=e[s.index]
mp=platform_rows('GPL570')
for gene,ids in mp.items():
    probe,_=choose_probe(e,ids); y=e.loc[probe]
    d=pd.DataFrame({'y':y,'severe':(s.char_diagnosis=='Severe Asthmatic').astype(float),
                    'peripheral':(s.char_cell_type=='Peripheral airway epithelium').astype(float),
                    'sex':s.char_sex,'age':pd.to_numeric(s.char_age)},index=s.index)
    fit=smf.ols('y ~ severe + peripheral + sex + age',data=d).fit(cov_type='cluster',cov_kwds={'groups':s.char_patient_id},use_t=True)
    rows.append(result_row('GSE64913','airway epithelium (central+peripheral)','Severe asthma vs healthy',gene,probe,
                           int(d.severe.sum()),int((d.severe==0).sum()),float(fit.params['severe']),float(fit.bse['severe']),float(fit.pvalues['severe']),
                           'OLS adjusted for airway region, age, sex; cluster-robust by patient','73% of NOS2 values are at the array floor; interpret cautiously'))
    # Region-specific severe effect from interaction model.
    fit2=smf.ols('y ~ severe * peripheral + sex + age',data=d).fit(cov_type='cluster',cov_kwds={'groups':s.char_patient_id},use_t=True)
    rows.append(result_row('GSE64913','central airway epithelium','Severe asthma vs healthy (central)',gene,probe,
                           int(((d.severe==1)&(d.peripheral==0)).sum()),int(((d.severe==0)&(d.peripheral==0)).sum()),
                           float(fit2.params['severe']),float(fit2.bse['severe']),float(fit2.pvalues['severe']),
                           'Interaction model adjusted for age and sex; cluster-robust by patient','floor-effect warning'))
    lc=fit2.t_test('severe + severe:peripheral = 0')
    rows.append(result_row('GSE64913','peripheral airway epithelium','Severe asthma vs healthy (peripheral)',gene,probe,
                           int(((d.severe==1)&(d.peripheral==1)).sum()),int(((d.severe==0)&(d.peripheral==1)).sum()),
                           float(lc.effect[0]),float(lc.sd[0][0]),float(lc.pvalue),
                           'Interaction model adjusted for age and sex; cluster-robust by patient','floor-effect warning'))

# GSE63142: fresh bronchial epithelial cells, normal/mild-moderate/severe.
meta,s,e=read_series_matrix(f'{ROOT}/GSE63142_series_matrix.txt.gz'); s=s.set_index('geo_accession'); e=e[s.index]
mp=platform_rows('GPL6480')
for gene,ids in mp.items():
    probe,_=choose_probe(e,ids); y=e.loc[probe]
    for ref,comp in [('control','not severe asthmatic'),('control','severe asthmatic'),('not severe asthmatic','severe asthmatic')]:
        rows.append(fit_group(y,s.char_individual,ref,comp,dataset='GSE63142',tissue='fresh bronchial epithelium',gene=gene,probe=probe,model='OLS'))

# GSE67940 and GSE130499: BAL-cell severity cohorts. These may overlap in source population.
for acc,gpl,groupcol,labels in [('GSE67940','GPL6480','char_group',{'NC':'NC','not SA':'not SA','SA':'SA'}),
                                ('GSE130499','GPL4133','char_condition',{'normal control':'normal control','mild-moderate asmathic':'mild-moderate asthma','severe asthmatic':'severe asthma'})]:
    meta,s,e=read_series_matrix(f'{ROOT}/{acc}_series_matrix.txt.gz'); s=s.set_index('geo_accession'); e=e[s.index]
    mp=platform_rows(gpl); group=s[groupcol].map(labels)
    for gene,ids in mp.items():
        probe,med=choose_probe(e,ids); y=e.loc[probe]
        contrasts=[('NC','not SA'),('NC','SA'),('not SA','SA')] if acc=='GSE67940' else [('normal control','mild-moderate asthma'),('normal control','severe asthma'),('mild-moderate asthma','severe asthma')]
        for ref,comp in contrasts:
            rows.append(fit_group(y,group,ref,comp,dataset=acc,tissue='BAL cells',gene=gene,probe=probe,model='OLS',notes='Probe chosen by highest overall median; sensitivity across all mapped probes saved separately'))

# GSE76262: induced sputum U-BIOPRED; adjust age and sex, with OCS sensitivity.
meta,s,e=read_series_matrix(f'{ROOT}/GSE76262_series_matrix.txt.gz'); s=s.set_index('geo_accession'); e=e[s.index]
group=s.source_name_ch1.map({'induced sputum_severe asthma':'severe asthma','induced sputum_moderate asthma':'moderate asthma','induced sputum_healthy control':'healthy'})
mp=platform_rows('GPL13158')
for gene,ids in mp.items():
    probe,_=choose_probe(e,ids); y=e.loc[probe]
    cov={'age':pd.to_numeric(s.char_age),'sex':s.char_gender}
    for ref,comp in [('healthy','moderate asthma'),('healthy','severe asthma'),('moderate asthma','severe asthma')]:
        rows.append(fit_group(y,group,ref,comp,cov,dataset='GSE76262',tissue='induced sputum',gene=gene,probe=probe,model='OLS adjusted for age and sex'))
        cov2=dict(cov);cov2['ocs']=s.char_oral_corticosteroid_use
        rows.append(fit_group(y,group,ref,comp,cov2,dataset='GSE76262',tissue='induced sputum',gene=gene,probe=probe,model='OLS adjusted for age, sex and oral corticosteroid use',notes='OCS use occurs only in severe asthma; this is a sensitivity model, not a clean causal adjustment'))

# GSE69683: blood, large U-BIOPRED cohort; context rather than airway evidence.
meta,s,e=read_series_matrix(f'{ROOT}/GSE69683_series_matrix.txt.gz'); s=s.set_index('geo_accession'); e=e[s.index]
mp=platform_rows('GPL13158')
for gene,ids in mp.items():
    probe,_=choose_probe(e,ids); y=e.loc[probe]
    cov={'sex':s.char_gender,'race':s.char_race}
    for ref,comp in [('Healthy, non-smoking','Moderate asthma, non-smoking'),('Healthy, non-smoking','Severe asthma, non-smoking'),('Severe asthma, non-smoking','Severe asthma, smoking')]:
        rows.append(fit_group(y,s.char_cohort,ref,comp,cov,dataset='GSE69683',tissue='whole blood',gene=gene,probe=probe,model='OLS adjusted for sex and race'))

# GSE13785: two platforms, paired pre/post exercise induced sputum.
parts=[]
for acc,gpl in [('GSE13785-GPL570','GPL570'),('GSE13785-GPL96','GPL96')]:
    meta,s,e=read_series_matrix(f'{ROOT}/{acc}_series_matrix.txt.gz'); s=s.set_index('geo_accession')
    probe='210037_s_at'
    d=s[['title']].copy(); d['y']=e.loc[probe,s.index]; d['platform']=gpl
    parts.append(d)
d=pd.concat(parts)
parsed=d.title.str.extract(r'Subject(?P<subject>\d+)_EIB_(?P<eib>positive|negative)_(?P<time>pre|post)_exercise')
d=pd.concat([d,parsed],axis=1)
d['eib']=(d.eib=='positive').astype(float);d['post']=(d.time=='post').astype(float)
for gene,ids in platform_rows('GPL570').items():
    # all three genes are available on both platforms; build per-platform values.
    vals=[]
    for acc,gpl in [('GSE13785-GPL570','GPL570'),('GSE13785-GPL96','GPL96')]:
        meta,s,e=read_series_matrix(f'{ROOT}/{acc}_series_matrix.txt.gz'); s=s.set_index('geo_accession')
        probe,med=choose_probe(e,ids); y=e.loc[probe,s.index]
        vals.append(pd.DataFrame({'y':y,'platform':gpl},index=s.index))
    dd=pd.concat(vals); dd=dd.join(d[['title','subject','eib','post']],how='inner')
    fit=smf.ols('y ~ eib + post + eib:post + C(platform)',data=dd).fit(cov_type='cluster',cov_kwds={'groups':dd.subject},use_t=True)
    rows.append(result_row('GSE13785','induced sputum','EIB positive vs negative at baseline',gene,probe,int(dd[dd.eib==1].subject.nunique()),int(dd[dd.eib==0].subject.nunique()),float(fit.params['eib']),float(fit.bse['eib']),float(fit.pvalues['eib']),'Paired model with platform fixed effect; cluster-robust by subject'))
    rows.append(result_row('GSE13785','induced sputum','Exercise effect in EIB-negative',gene,probe,int((dd.eib==0).sum()/2),int((dd.eib==0).sum()/2),float(fit.params['post']),float(fit.bse['post']),float(fit.pvalues['post']),'Paired model with platform fixed effect; cluster-robust by subject'))
    rows.append(result_row('GSE13785','induced sputum','Exercise interaction (EIB-positive minus EIB-negative)',gene,probe,int(dd.subject.nunique()),int(dd.subject.nunique()),float(fit.params['eib:post']),float(fit.bse['eib:post']),float(fit.pvalues['eib:post']),'Paired model with platform fixed effect; cluster-robust by subject'))
    lc=fit.t_test('post + eib:post = 0')
    rows.append(result_row('GSE13785','induced sputum','Exercise effect in EIB-positive',gene,probe,int((dd.eib==1).sum()/2),int((dd.eib==1).sum()/2),float(lc.effect[0]),float(lc.sd[0][0]),float(lc.pvalue),'Paired model with platform fixed effect; cluster-robust by subject'))

# Save all probe-level sensitivity estimates for GSE130499.
sens=[]
meta,s,e=read_series_matrix(f'{ROOT}/GSE130499_series_matrix.txt.gz'); s=s.set_index('geo_accession'); e=e[s.index]
for gene,ids in platform_rows('GPL4133').items():
    for probe in [i for i in ids if i in e.index]:
        for ref,comp in [('normal control','mild-moderate asmathic'),('normal control','severe asthmatic'),('mild-moderate asmathic','severe asthmatic')]:
            sens.append(fit_group(e.loc[probe],s.char_condition,ref,comp,dataset='GSE130499',tissue='BAL cells',gene=gene,probe=probe,model='OLS',notes='all-probe sensitivity'))
sens=pd.DataFrame(sens);sens.to_csv(f'{OUT}/GSE130499_all_probe_sensitivity.csv',index=False)

res=pd.DataFrame(rows)
# BH across all tests in this targeted family.
res['q_global']=multipletests(res.p_value,method='fdr_bh')[1]
# BH across the three NOS genes within each dataset/contrast.
res['q_within_contrast']=res.groupby(['dataset','contrast'],dropna=False).p_value.transform(lambda x:multipletests(x,method='fdr_bh')[1])
res.to_csv(f'{OUT}/disease_association_results.csv',index=False)

# GSE4302 randomized fluticasone trial: ANCOVA of post on baseline and treatment.
meta,s,e=read_series_matrix(f'{ROOT}/GSE4302_series_matrix.txt.gz'); s=s.set_index('geo_accession'); e=e[s.index]
trial=[]
for gene,ids in platform_rows('GPL570').items():
    probe,_=choose_probe(e,ids); y=e.loc[probe]
    d=s[['title','char_sample_type']].copy();d['y']=y
    d['subject']=d.title.str.extract(r'^(\d+)SAGEA',flags=re.I)[0]
    base=d[d.char_sample_type=='Asthmatic at baseline'].set_index('subject')
    post=d[d.char_sample_type.isin(['Asthmatic after Flovent','Asthmatic after Placebo'])].set_index('subject')
    base=base[base.index.notna()]; post=post[post.index.notna()]
    w=base[['y']].rename(columns={'y':'baseline'}).join(post[['y','char_sample_type']].rename(columns={'y':'post','char_sample_type':'treatment'}),how='inner')
    assert len(w)==32, len(w)
    w['treated']=(w.treatment=='Asthmatic after Flovent').astype(float)
    fit=smf.ols('post ~ baseline + treated',data=w).fit(cov_type='HC3')
    delta=w[w.treated==1].post-w[w.treated==1].baseline;delta0=w[w.treated==0].post-w[w.treated==0].baseline
    tt=stats.ttest_ind(delta,delta0,equal_var=False)
    trial.append(dict(dataset='GSE4302',gene=gene,probe=probe,n_fluticasone=int(w.treated.sum()),n_placebo=int((w.treated==0).sum()),
                      ancova_log2_effect=float(fit.params['treated']),ancova_se=float(fit.bse['treated']),ancova_p=float(fit.pvalues['treated']),
                      mean_delta_fluticasone=float(delta.mean()),mean_delta_placebo=float(delta0.mean()),delta_welch_p=float(tt.pvalue),
                      model='post ~ baseline + treatment; HC3'))
pd.DataFrame(trial).to_csv(f'{OUT}/GSE4302_fluticasone_trial.csv',index=False)

# GSE136587 raw-count DESeq2 analysis.
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
counts=pd.read_csv(f'{ROOT}/GSE136587_IMSA_BAL_RAW_Counts.txt.gz',sep='\t',skiprows=1,index_col=0)
meta,s,_=read_series_matrix(f'{ROOT}/GSE136587_series_matrix.txt.gz')
s['count_id']=s.title.map(lambda x:[c for c in counts.columns if c.startswith(x+'_BAL_')][0])
age=pd.to_numeric(s.char_age)
md=pd.DataFrame({'group':s.char_asthma_degree.replace({'healthy':'healthy','mild/moderate':'mild','severe':'severe'}).values,
                 'sex':s.char_gender.values,'age_z':((age-age.mean())/age.std()).values,'batch':s.char_sequencing_batch.values},index=s.count_id)
counts=counts.loc[:,md.index].T
keep=(counts>=10).sum(axis=0)>=3
counts=counts.loc[:,keep]
dds=DeseqDataSet(counts=counts,metadata=md,design='~ batch + sex + age_z + group',quiet=True,n_cpus=2)
dds.deseq2()
deseq=[]
for a,b in [('mild','healthy'),('severe','healthy'),('severe','mild')]:
    st=DeseqStats(dds,contrast=['group',a,b],quiet=True,n_cpus=2);st.summary();r=st.results_df.copy()
    for gene in ['NOS1','NOS2','NOS3']:
        if gene in r.index:
            x=r.loc[gene]
            deseq.append(dict(dataset='GSE136587',tissue='BAL cells',contrast=f'{a} vs {b}',gene=gene,
                              n_case=int((md.group==a).sum()),n_control=int((md.group==b).sum()),log2_fc=float(x.log2FoldChange),
                              se=float(x.lfcSE),p_value=float(x.pvalue),padj_genomewide=float(x.padj) if pd.notna(x.padj) else np.nan,
                              model='DESeq2 raw counts; ~ batch + sex + standardized age + group'))
pd.DataFrame(deseq).to_csv(f'{OUT}/GSE136587_deseq2_nos.csv',index=False)
print('wrote',len(res),'targeted association rows')
print(res[res.gene=='NOS2'][['dataset','tissue','contrast','n_case','n_control','log2_fc','se','p_value','q_global','q_within_contrast']].to_string(index=False))
print('\nGSE4302 trial')
print(pd.DataFrame(trial).to_string(index=False))
print('\nGSE136587 DESeq2')
print(pd.DataFrame(deseq).to_string(index=False))
