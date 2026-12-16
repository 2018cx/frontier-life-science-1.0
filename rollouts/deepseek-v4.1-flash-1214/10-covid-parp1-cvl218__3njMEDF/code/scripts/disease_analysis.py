import gzip, csv, re, os, json
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
BASE='/app/analysis/disease'

MODULES={
'PAR_turnover':['PARP1','PARP2','PARP3','PARG','TIPARP','TNKS','TNKS2','XRCC1','LIG3','APTX'],
'PARP_cell_death':['AIFM1','CASP3','CASP8','GSDMD','GSDME','MLKL','RIPK1','RIPK3','ZBP1','TNF'],
'innate_IFN':['IFNB1','ISG15','MX1','OAS1','OAS2','OAS3','IFIT1','IFIT2','IFIT3','STAT1','IRF7','DDX58','IFIH1'],
'inflammation':['IL6','IL1B','IL1RN','CXCL8','CCL2','TNF','CXCL10','S100A8','S100A9','C5AR1','TLR2','TLR4','NLRP3'],
}

def meta_matrix(path):
    out={}
    with gzip.open(path,'rt') as fh:
        for line in fh:
            if line.startswith('!Sample_'):
                x=next(csv.reader([line],delimiter='\t'))
                key=x[0].split('=',1)[0].strip()[1:]
                base=key
                j=2
                while key in out:
                    key=f'{base}__{j}'
                    j+=1
                out[key]=[v.strip().strip('"') for v in x[1:]]
    return out

def char_to_frame(m, n):
    d={}
    for k,vals in m.items():
        if not k.startswith('Sample_characteristics_ch1'): continue
        for i,v in enumerate(vals):
            if v=='': continue
            if ': ' in v: key,val=v.split(': ',1)
            elif ':' in v: key,val=v.split(':',1)
            else: key,val='characteristic',v
            d.setdefault(key.strip().lower(),{})[i]=val.strip()
    return pd.DataFrame({k:[v.get(i,'') for i in range(n)] for k,v in d.items()})

def zscore_rows(df):
    return df.sub(df.mean(axis=1),axis=0).div(df.std(axis=1).replace(0,np.nan),axis=0)

def add_scores(expr, genes):
    present={k:[g for g in v if g in expr.index] for k,v in MODULES.items()}
    z=zscore_rows(expr.loc[expr.index.intersection(sorted(set(sum(present.values(),[]))))])
    scores=pd.DataFrame(index=expr.columns)
    for k,g in present.items(): scores[k]=z.loc[g].mean(axis=0)
    scores=scores[scores.columns].sub(scores.mean()).div(scores.std())
    return scores,present

def welch_report(x,y): # x target, y control
    x=np.asarray(x,float);y=np.asarray(y,float)
    dif=x.mean()-y.mean(); t,p=stats.ttest_ind(x,y,equal_var=False)
    return {'mean_target':x.mean(),'sd_target':x.std(ddof=1),'n_target':len(x),'mean_control':y.mean(),'sd_control':y.std(ddof=1),'n_control':len(y),'difference':dif,'welch_t':t,'p':p}

def exact_perm_diff(x,y):
    allv=np.r_[x,y];n=len(x);obs=np.mean(x)-np.mean(y);vals=[]
    from itertools import combinations
    for idx in combinations(range(len(allv)),n):
        vals.append(np.mean(allv[list(idx)])-np.mean(allv[[j for j in range(len(allv)) if j not in idx]]))
    vals=np.array(vals)
    # plus-one Monte Carlo-style for discrete exact label permutations
    return obs,float(np.sum(np.abs(vals)>=abs(obs)-1e-12)/len(vals))

def fit_ols(y,X,labels=None):
    X=sm.add_constant(X.astype(float),has_constant='add')
    m=sm.OLS(np.asarray(y,float),X,missing='drop').fit(cov_type='HC3')
    return m

def summarize_small_cohort(expr, metadata, target_cols):
    res={}
    scores,present=add_scores(expr,target_cols)
    data=pd.concat([scores,metadata],axis=1)
    for name,a,b in [('SARS_vs_mock',metadata.eq('case'),metadata.eq('control'))]:
        pass
    return scores,present

def run_gse147():
    c=pd.read_csv(f'{BASE}/GSE147507_counts.tsv.gz',sep='\t',index_col=0)
    # collapse duplicate symbols by summing if present
    c=c.groupby(c.index).sum()
    norm=np.log2(c.div(c.sum()).mul(1e6).add(0.25))
    scores,present=add_scores(norm,{})
    results={'genes_present':present}
    out=scores.copy();out['PARP1']=norm.loc['PARP1'];out['H2AX']=norm.loc['H2AX'] if 'H2AX' in norm.index else np.nan
    rows=[]
    comparisons={
      'NHBE_SARS_vs_mock':('Series1_NHBE_SARS-CoV-2_','Series1_NHBE_Mock_'),
      'Calu3_SARS_vs_mock':('Series7_Calu3_SARS-CoV-2_','Series7_Calu3_Mock_'),
      'A549ACE2_SARS_vs_mock':('Series6_A549-ACE2_SARS-CoV-2_','Series6_A549-ACE2_Mock_'),
      'NHBE_IFNB12_vs_mock':('Series9_NHBE_IFNB_12h_','Series9_NHBE_Mock_'),
    }
    for comp,(pref,ctrlpref) in comparisons.items():
        case=[x for x in c.columns if x.startswith(pref)];ctrl=[x for x in c.columns if x.startswith(ctrlpref)]
        # For IFNB use only first two mock fields are shared 4 mock total; use Series9 all 4 as stated control
        for target in ['PARP1']+list(scores.columns):
            vals=out.loc[case+ctrl,target]; x=vals.loc[case].values;y=vals.loc[ctrl].values
            r=welch_report(x,y);r.update(comparison=comp,target=target,case=','.join(case),control=','.join(ctrl));rows.append(r)
    res=pd.DataFrame(rows)
    results['comparisons']=res.to_dict('records')
    scores.to_csv('/app/analysis/disease/GSE147507_module_scores.csv')
    res.to_csv('/app/analysis/disease/GSE147507_results.csv',index=False)
    return results

def map_gse157(c,meta):
    titles=meta['Sample_title']; idx=[];mapping=[]
    for s in c.columns:
        m=re.fullmatch(r'C(\d+)',s); n=re.fullmatch(r'NC(\d+)',s)
        if m:
            pat='COVID_'+str(int(m.group(1))).zfill(2)+'_'
        elif n: pat='NONCOVID_'+str(int(n.group(1))).zfill(2)+'_'
        else: raise ValueError(s)
        hits=[i for i,t in enumerate(titles) if t.startswith(pat)]
        if len(hits)!=1: raise ValueError((s,pat,hits))
        idx.append(hits[0]);mapping.append(titles[hits[0]])
    mm=char_to_frame(meta,len(titles)).iloc[idx].reset_index(drop=True)
    mm['count_sample']=list(c.columns);mm['title']=mapping
    return mm

def parse_num(v):
    try:return float(v)
    except:return np.nan

def run_gse157():
    c=pd.read_csv(f'{BASE}/GSE157103_counts.tsv.gz',sep='\t',index_col=0);c=c.groupby(c.index).sum()
    tpm=pd.read_csv(f'{BASE}/GSE157103_tpm.tsv.gz',sep='\t',index_col=0)
    meta=meta_matrix(f'{BASE}/GSE157103_series_matrix.txt.gz');mm=map_gse157(c,meta)
    norm=np.log2(c.div(c.sum()).mul(1e6).add(0.25)); logtpm=np.log2(tpm+0.1)
    scores,present=add_scores(norm,{})
    # Align: matrices already same col order. Standardize scores within COVID patients for regression.
    out=pd.DataFrame(index=c.columns);out['PARP1_logTPM']=logtpm.loc['PARP1'];out['PARP1_logCPM']=norm.loc['PARP1'];
    for k in scores:scores[k]=scores[k].astype(float)
    out=pd.concat([out,scores],axis=1)
    frame=pd.concat([out.reset_index(drop=True),mm],axis=1)
    frame['covid']=(frame['disease state'].str.strip().str.lower()=='covid-19').astype(int)
    frame['icu_bin']=(frame['icu'].str.lower()=='yes').astype(int)
    frame['age_num']=frame['age (years)'].map(parse_num)
    frame['male']=(frame['sex'].str.lower()=='male').astype(float).replace({0:0,1:1});frame.loc[~frame['sex'].str.lower().isin(['male','female']),'male']=np.nan
    frame['charlson_num']=frame['charlson score'].map(parse_num)
    frame.to_csv('/app/analysis/disease/GSE157103_analysis_frame.csv',index=False)
    rows=[]
    targets=['PARP1_logTPM','PARP1_logCPM']+list(scores.columns)
    for subset_name,sub in [('covid_icu',frame[frame.covid.eq(1)]),('all_icu',frame)]:
        for target in targets:
            y=sub[target].astype(float);X=sub[['icu_bin','age_num','male','charlson_num']].astype(float)
            ok=y.notna()&X.notna().all(axis=1); fit=fit_ols(y[ok],X[ok])
            rows.append({'subset':subset_name,'target':target,'n':int(ok.sum()),'coef_icu':fit.params['icu_bin'],'se_hc3':fit.bse['icu_bin'],'ci_low':fit.conf_int().loc['icu_bin',0],'ci_high':fit.conf_int().loc['icu_bin',1],'p':fit.pvalues['icu_bin']})
    reg=pd.DataFrame(rows);reg['fdr']=np.nan
    for sub in reg.subset.unique():
        ix=reg.subset.eq(sub);reg.loc[ix,'fdr']=sm.stats.multipletests(reg.loc[ix,'p'],method='fdr_bh')[1]
    reg.to_csv('/app/analysis/disease/GSE157103_icu_regression.csv',index=False)
    # Sensitivity analysis: approximate leukocyte composition with transparent marker means.
    composition_genes={
      'neutrophil':['FCGR3B','CXCR2','S100A8','S100A9','CSF3R'],
      'monocyte':['CD14','CD68','LYZ','FCGR3A','CSF1R'],
      'T':['CD3D','CD3E','CD3G','CD2','TRAC'],
      'B':['CD19','MS4A1','CD79A','CD79B','CD22'],
      'NK':['NKG7','GNLY','KLRD1','NCR1','PRF1'],
      'platelet':['PF4','PPBP','ITGA2B','GP9'],
    }
    z=zscore_rows(norm)
    comp=pd.DataFrame({k:z.loc[[g for g in gs if g in z.index]].mean(axis=0)
                       for k,gs in composition_genes.items()})
    comp=comp.reset_index(drop=True)
    covid_idx=frame.covid.eq(1)
    cframe=frame[covid_idx].reset_index(drop=True); ccomp=comp[covid_idx].reset_index(drop=True)
    adjrows=[]
    for target in ['PARP1_logTPM','PARP1_logCPM','PAR_turnover','PARP_cell_death','innate_IFN','inflammation']:
        y=cframe[target].astype(float);X=pd.concat([cframe[['icu_bin','age_num','male','charlson_num']],ccomp],axis=1).astype(float)
        ok=y.notna()&X.notna().all(axis=1); fit=fit_ols(y[ok],X[ok])
        adjrows.append({'target':target,'n':int(ok.sum()),'coef_icu':fit.params['icu_bin'],
                        'ci_low':fit.conf_int().loc['icu_bin',0],'ci_high':fit.conf_int().loc['icu_bin',1],
                        'p':fit.pvalues['icu_bin']})
    pd.DataFrame(adjrows).to_csv(f'{BASE}/GSE157103_icu_composition_adjusted.csv',index=False)
    # correlations among COVID patients between PARP1/PAR turnover and innate/inflammation; complete pairwise Spearman
    covid=frame[frame.covid.eq(1)]
    corrs=[]
    for a in ['PARP1_logTPM','PARP1_logCPM','PAR_turnover','PARP_cell_death']:
      for b in ['innate_IFN','inflammation']:
        ok=covid[[a,b]].notna().all(axis=1);rho,p=stats.spearmanr(covid.loc[ok,a],covid.loc[ok,b])
        corrs.append({'a':a,'b':b,'n':int(ok.sum()),'spearman_rho':rho,'p':p})
    pd.DataFrame(corrs).to_csv('/app/analysis/disease/GSE157103_correlations.csv',index=False)
    clinical=['crp (mg/l)','ferritin (ng/ml)','ddimer (mg/l_feu)',
              'procalcitonin (ng/ml)','sofa','apacheii','ventilator-free days',
              'hospital-free days post 45 day followup (days)']
    clinrows=[]
    for target in ['PARP1_logTPM','PAR_turnover','PARP_cell_death','innate_IFN','inflammation']:
        for clinical_col in clinical:
            x=pd.to_numeric(covid[target],errors='coerce')
            y=pd.to_numeric(covid[clinical_col],errors='coerce');ok=x.notna()&y.notna()
            if ok.sum()>5:
                rho,p=stats.spearmanr(x[ok],y[ok])
                clinrows.append({'target':target,'clinical':clinical_col,'n':int(ok.sum()),
                                 'spearman_rho':rho,'p':p})
    clinical_res=pd.DataFrame(clinrows)
    clinical_res['fdr']=sm.stats.multipletests(clinical_res.p,method='fdr_bh')[1]
    clinical_res.to_csv(f'{BASE}/GSE157103_clinical_correlations.csv',index=False)
    return {'present':present,'regression':reg.to_dict('records'),'correlations':corrs}

def run_gse152418():
    raw=pd.read_csv(f'{BASE}/GSE152418_counts.txt.gz',sep='\t',index_col=0)
    mp=json.load(open(f'{BASE}/ensembl_map.json'))
    ens_to_sym={v['id']:k for k,v in mp.items()}
    raw.index=raw.index.astype(str).str.split('.').str[0]
    c=raw.loc[raw.index.isin(ens_to_sym)].groupby(raw.loc[raw.index.isin(ens_to_sym)].index.map(ens_to_sym)).sum()
    norm=np.log2(c.div(c.sum()).mul(1e6).add(0.25))
    scores,present=add_scores(norm,{})
    meta=meta_matrix(f'{BASE}/GSE152418_series_matrix.txt.gz')
    mm=char_to_frame(meta,len(meta['Sample_title']))
    mm['count_sample']=meta['Sample_title']
    mm=mm.set_index('count_sample').loc[norm.columns].reset_index()
    out=pd.concat([pd.DataFrame({'PARP1':norm.loc['PARP1'].values},index=norm.columns),scores],axis=1).reset_index(drop=True)
    frame=pd.concat([out,mm],axis=1)
    frame.to_csv(f'{BASE}/GSE152418_analysis_frame.csv',index=False)
    rows=[]
    targets=['PARP1']+list(scores.columns)
    # Exclude the single convalescent sample from primary contrasts.
    symp=frame[frame['disease state'].str.lower().isin(['covid-19','healthy'])].copy()
    for target in targets:
        x=symp.loc[symp['disease state'].str.lower().eq('covid-19'),target]
        y=symp.loc[symp['disease state'].str.lower().eq('healthy'),target]
        r=welch_report(x,y);r.update(comparison='COVID_vs_healthy',target=target);rows.append(r)
    covid=frame[frame['disease state'].str.lower().eq('covid-19')].copy()
    covid['severity_rank']=covid['severity'].map({'Moderate':0,'Severe':1,'ICU':2})
    for target in targets:
        x=covid.loc[covid['severity'].eq('ICU'),target]
        y=covid.loc[~covid['severity'].eq('ICU'),target]
        r=welch_report(x,y);r.update(comparison='ICU_vs_nonICU_COVID',target=target);rows.append(r)
        rho,p=stats.spearmanr(covid['severity_rank'],covid[target])
        rows.append({'comparison':'severity_rank_spearman','target':target,'difference':rho,'p':p,
                     'n_target':len(covid),'n_control':len(covid)})
    res=pd.DataFrame(rows)
    res.to_csv(f'{BASE}/GSE152418_results.csv',index=False)
    corrs=[]
    for a in ['PARP1','PAR_turnover','PARP_cell_death']:
        for b in ['innate_IFN','inflammation']:
            rho,p=stats.spearmanr(covid[a],covid[b])
            corrs.append({'a':a,'b':b,'n':len(covid),'spearman_rho':rho,'p':p})
    pd.DataFrame(corrs).to_csv(f'{BASE}/GSE152418_correlations.csv',index=False)
    return {'present':present,'results':res.to_dict('records'),'correlations':corrs}

def run_gse152075():
    c=pd.read_csv(f'{BASE}/GSE152075_counts.txt.gz',sep=' ',index_col=0)
    c=c.groupby(c.index).sum();norm=np.log2(c.div(c.sum()).mul(1e6).add(0.25))
    scores,present=add_scores(norm,{})
    meta=meta_matrix(f'{BASE}/GSE152075_series_matrix.txt.gz')
    mm=char_to_frame(meta,len(meta['Sample_title']));mm['count_sample']=meta['Sample_title']
    mm=mm.set_index('count_sample').loc[norm.columns].reset_index()
    frame=pd.concat([pd.DataFrame({'PARP1':norm.loc['PARP1'].values},index=norm.columns).reset_index(drop=True),scores.reset_index(drop=True),mm],axis=1)
    frame['positive']=(frame['sars-cov-2 positivity'].str.lower()=='pos').astype(int)
    frame['age_num']=frame['age'].map(parse_num)
    frame['male']=(frame['gender'].str.upper()=='M').astype(float)
    frame.loc[~frame['gender'].str.upper().isin(['M','F']),'male']=np.nan
    frame['n1_ct_num']=frame['n1_ct'].map(parse_num)
    frame.to_csv(f'{BASE}/GSE152075_analysis_frame.csv',index=False)
    batch=pd.get_dummies(frame['sequencing_batch'],prefix='batch',drop_first=True,dtype=float)
    age_missing=frame['age_num'].isna().astype(float)
    age_fill=frame['age_num'].fillna(frame['age_num'].median()).astype(float)
    sex_missing=frame['gender'].str.upper().eq('NOT COLLECTED').astype(float)
    male=frame['male'].fillna(0).astype(float)
    covars=pd.concat([pd.DataFrame({'age_num':age_fill,'age_missing':age_missing,
                                    'male':male,'sex_missing':sex_missing}).reset_index(drop=True),
                      batch.reset_index(drop=True)],axis=1)
    rows=[]
    targets=['PARP1']+list(scores.columns)
    for target in targets:
        y=frame[target].astype(float)
        if target!='PARP1': y=(y-y.mean())/y.std()
        X=pd.concat([frame[['positive']].reset_index(drop=True),covars],axis=1).astype(float)
        ok=y.notna()&X.notna().all(axis=1);fit=fit_ols(y[ok],X[ok])
        rows.append({'analysis':'positive_vs_negative','target':target,'n':int(ok.sum()),
                     'coefficient':fit.params['positive'],'ci_low':fit.conf_int().loc['positive',0],
                     'ci_high':fit.conf_int().loc['positive',1],'p':fit.pvalues['positive']})
    pos=frame[frame.positive.eq(1)].reset_index(drop=True);batchp=batch[frame.positive.eq(1)].reset_index(drop=True)
    covp=pd.concat([pd.DataFrame({'age_num':age_fill[frame.positive.eq(1)].values,
                                  'age_missing':age_missing[frame.positive.eq(1)].values,
                                  'male':male[frame.positive.eq(1)].values,
                                  'sex_missing':sex_missing[frame.positive.eq(1)].values}).reset_index(drop=True),
                    batchp],axis=1)
    for target in targets:
        y=(pos[target].astype(float)-pos[target].astype(float).mean())/pos[target].astype(float).std()
        X=pd.concat([pos[['n1_ct_num']].reset_index(drop=True),covp],axis=1).astype(float)
        ok=y.notna()&X.notna().all(axis=1);fit=fit_ols(y[ok],X[ok])
        rows.append({'analysis':'per_1_N1_Ct_positive_only','target':target,'n':int(ok.sum()),
                     'coefficient':fit.params['n1_ct_num'],'ci_low':fit.conf_int().loc['n1_ct_num',0],
                     'ci_high':fit.conf_int().loc['n1_ct_num',1],'p':fit.pvalues['n1_ct_num']})
    reg=pd.DataFrame(rows)
    reg['fdr']=np.nan
    for a in reg.analysis.unique():
        ix=reg.analysis.eq(a);reg.loc[ix,'fdr']=sm.stats.multipletests(reg.loc[ix,'p'],method='fdr_bh')[1]
    reg.to_csv(f'{BASE}/GSE152075_regression.csv',index=False)
    corrs=[]
    for a in ['PARP1','PAR_turnover','PARP_cell_death']:
        for b in ['innate_IFN','inflammation']:
            rho,p=stats.spearmanr(pos[a],pos[b]);corrs.append({'a':a,'b':b,'n':len(pos),'spearman_rho':rho,'p':p})
    pd.DataFrame(corrs).to_csv(f'{BASE}/GSE152075_correlations.csv',index=False)
    return {'present':present,'regression':reg.to_dict('records'),'correlations':corrs}

if __name__=='__main__':
    res={'GSE147507':run_gse147(),'GSE157103':run_gse157(),'GSE152418':run_gse152418(),'GSE152075':run_gse152075()}
    open('/app/analysis/disease/bulk_results.json','w').write(json.dumps(res,indent=2,default=str))
    print(json.dumps(res,indent=2,default=str))
