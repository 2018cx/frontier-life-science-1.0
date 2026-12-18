import csv,zipfile,re,json,math
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu,fisher_exact
from itertools import combinations
rng=np.random.default_rng(20261217)

def mutation_annotations(path):
    m=pd.read_csv(path,low_memory=False)
    m=m[m.gene_symbol.isin(['EGFR','KRAS']) & (m.coding=='t')].copy()
    pc=m.protein_mutation.fillna('').astype(str)
    pos=pc.str.extract(r'p\.[A-Z]([0-9]+)')[0].astype(float)
    m['pos']=pos
    m['egfr_l858r']=(m.gene_symbol=='EGFR') & pc.str.contains(r'p\.L858R$',regex=True)
    m['egfr_ex19del']=(m.gene_symbol=='EGFR') & m.effect.eq('inframe') & pc.str.contains('del',case=False) & m.pos.between(743,760)
    m['egfr_acquired']=(m.gene_symbol=='EGFR') & pc.str.contains(r'T790M|C797S')
    m['kras_driver']=(m.gene_symbol=='KRAS') & (m.cancer_driver=='t')
    return m
mut=mutation_annotations('/app/analysis/raw/sanger/selected_mutations_all.csv')
def collapse_mut(sub):
    out={}
    for mid,g in sub.groupby('model_id'):
        out[mid]={'egfr_coding':bool((g.gene_symbol=='EGFR').any()),
                  'egfr_l858r':bool(g.egfr_l858r.any()),'egfr_ex19del':bool(g.egfr_ex19del.any()),
                  'egfr_acquired':bool(g.egfr_acquired.any()),'kras_driver':bool(g.kras_driver.any()),
                  'mutations':sorted(set(g[g.gene_symbol=='EGFR'].protein_mutation.astype(str)))}
    return out
mc=collapse_mut(mut)

def read_project_score():
    p='/app/analysis/raw/sanger/Project_Score2_fitness_scores.zip';n='Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_fold_change_values_20250624.tsv'
    rec=[]
    with zipfile.ZipFile(p) as z,z.open(n) as f:
        r=csv.reader((x.decode() for x in f),delimiter='\t');names=next(r);ids=next(r);src=next(r);qc=next(r);next(r)
        for row in r:
            if row[1] in ['EGFR','KRAS']:
                for name,mid,s,q,v in zip(names[3:],ids[3:],src[3:],qc[3:],row[3:]):
                    if q=='TRUE' and v not in ('','NA','nan'):
                        try:rec.append({'gene':row[1],'model_id':mid,'model_name':name,'source':s,'value':float(v)})
                        except ValueError:pass
    long=pd.DataFrame(rec)
    wide=long.groupby(['gene','model_id','source']).value.mean().unstack('gene').reset_index()
    combined=long.groupby(['gene','model_id']).value.mean().unstack('gene').reset_index()
    meta=pd.read_csv('/app/analysis/raw/sanger/model_list_20261013.csv',low_memory=False)
    meta=meta[['model_id','model_name','cancer_type_detail']]
    return long,wide.merge(meta,on='model_id'),combined.merge(meta,on='model_id')
ps_long,ps_src,ps=read_project_score()

def annotate_df(df,idcol,subtypecol):
    rows=[]
    for _,r in df.iterrows():
        a=mc.get(r[idcol],{})
        act=a.get('egfr_l858r',False) or a.get('egfr_ex19del',False)
        acq=a.get('egfr_acquired',False)
        rows.append({'egfr_activating_only':act and not acq,'egfr_acquired_activating':act and acq,
                     'egfr_mutation_negative':not a.get('egfr_coding',False),
                     'egfr_other_coding':a.get('egfr_coding',False) and not act,
                     'kras_driver':a.get('kras_driver',False),'egfr_calls':';'.join(a.get('mutations',[]))})
    out=pd.concat([df.reset_index(drop=True),pd.DataFrame(rows)],axis=1)
    out['strict_luad']=out[subtypecol].fillna('').str.contains('Lung Adenocarcinoma') & ~out[subtypecol].fillna('').str.contains('Bronchiolo-Alveolar')
    return out
ps=annotate_df(ps,'model_id','cancer_type_detail')
ps_src=annotate_df(ps_src,'model_id','cancer_type_detail')

def cliffs(a,b):
    a=np.asarray(a);b=np.asarray(b)
    return float((np.sign(a[:,None]-b[None,:])).mean())
def exact_mean_perm(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float);z=np.r_[a,b];n=len(a);obs=a.mean()-b.mean();tot=0;ge=0
    from math import comb
    C=comb(len(z),n)
    if C<=200000:
        for ix in combinations(range(len(z)),n):
            mask=np.zeros(len(z),bool);mask[list(ix)]=1;d=z[mask].mean()-z[~mask].mean()
            ge+=abs(d)>=abs(obs)-1e-12;tot+=1
        return ge/tot,'exact'
    for _ in range(100000):
        q=rng.permutation(z);d=q[:n].mean()-q[n:].mean();ge+=abs(d)>=abs(obs)-1e-12
    return (ge+1)/100001,'monte_carlo'
def contrast(df,a,b,col='EGFR'):
    x=df.loc[a,col].dropna().values;y=df.loc[b,col].dropna().values
    if len(x)<2 or len(y)<2:return None
    diff=float(x.mean()-y.mean());p,pt=exact_mean_perm(x,y)
    try:mp=float(mannwhitneyu(x,y,alternative='two-sided',method='exact').pvalue)
    except Exception:mp=float(mannwhitneyu(x,y,alternative='two-sided').pvalue)
    loo=[float(np.delete(x,i).mean()-y.mean()) for i in range(len(x))]
    return {'n_case':len(x),'n_control':len(y),'case_mean':float(x.mean()),'control_mean':float(y.mean()),
            'mean_difference_case_minus_control':diff,'case_median':float(np.median(x)),'control_median':float(np.median(y)),
            'case_IQR':[float(np.percentile(x,25)),float(np.percentile(x,75))],
            'control_IQR':[float(np.percentile(y,25)),float(np.percentile(y,75))],
            'cliffs_delta':cliffs(x,y),'mann_whitney_p':mp,'mean_permutation_p':p,'permutation_method':pt,
            'case_leave_one_out_differences':loo}

def stats_for(df,label):
    d=df[df.strict_luad].copy();a=d.egfr_activating_only;w=d.egfr_mutation_negative;k=d.kras_driver & w
    res={'label':label,'luad_n':len(d),'groups':{
        'activating_only':{'n':int(a.sum()),'models':d.loc[a,['model_id','EGFR','KRAS']].to_dict('records')},
        'mutation_negative':{'n':int(w.sum())},'kras_driver_egfr_mutation_negative':{'n':int(k.sum())},
        'acquired_activating':{'n':int(d.egfr_acquired_activating.sum()),'models':d.loc[d.egfr_acquired_activating,['model_id','EGFR','KRAS']].to_dict('records')}},
        'EGFR_activating_vs_mutation_negative':contrast(d,a,w),
        'EGFR_activating_vs_KRAS_driver':contrast(d,a,k),
        'KRAS_activating_vs_KRAS_driver':contrast(d,a,k,'KRAS')}
    d['driver_contrast_EGFR_minus_KRAS']=d.EGFR-d.KRAS
    res['driver_contrast_activating_vs_mutation_negative']=contrast(d,a,w,'driver_contrast_EGFR_minus_KRAS')
    res['driver_contrast_activating_vs_KRAS_driver']=contrast(d,a,k,'driver_contrast_EGFR_minus_KRAS')
    return res,d
out={'project_score_combined':stats_for(ps,'Project Score2 combined model average')[0]}
out['project_score_Sanger_only']=stats_for(ps_src[ps_src.source=='Sanger'],'Project Score2 Sanger screens')[0]
out['project_score_Broad_only']=stats_for(ps_src[ps_src.source=='Broad'],'Project Score2 Broad screens')[0]

# Broader DepMap-derived archive (25Q2; processed and median-imputed by uploader)
d=pd.read_csv('/app/analysis/raw/depmap25q2_egfr_subset.csv')
ml=pd.read_csv('/app/analysis/raw/sanger/model_list_20261013.csv',low_memory=False)[['model_id','BROAD_ID']].dropna()
ml['BROAD_ID']=ml.BROAD_ID.str.split(';');ml=ml.explode('BROAD_ID')
d=d.merge(ml,left_on='model_id',right_on='BROAD_ID',how='inner',suffixes=('','_sanger'))
d=d.rename(columns={'model_id_sanger':'sanger_model_id'})
d=annotate_df(d,'sanger_model_id','oncotree_subtype')
out['depmap_25q2_processed']=stats_for(d,'DepMap-derived processed 25Q2 subset')[0]
out['depmap_25q2_processed']['note']='Third-party processed archive: models with >50 missing entries removed and remaining missing values median-imputed; not raw counts.'
open('/app/analysis/dependency_results.json','w').write(json.dumps(out,indent=2))
# Save model-level results used.
ps.to_csv('/app/analysis/project_score_model_level.csv',index=False)
d.to_csv('/app/analysis/depmap25q2_model_level.csv',index=False)
for k,v in out.items():
 print('\n'+k)
 for c in ['EGFR_activating_vs_mutation_negative','EGFR_activating_vs_KRAS_driver','driver_contrast_activating_vs_mutation_negative']:
  q=v.get(c);print(c, None if q is None else {x:q[x] for x in ['n_case','n_control','case_mean','control_mean','mean_difference_case_minus_control','cliffs_delta','mann_whitney_p','mean_permutation_p']})
