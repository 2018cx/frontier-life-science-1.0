import gzip,json,numpy as np,pandas as pd
from scipy import stats
from itertools import combinations
DATA='/app/analysis/data';OUT='/app/analysis/output'
mp=json.load(open(f'{DATA}/drug_entrez_map.json'))
ad=pd.read_csv(f'{OUT}/GSE261050_stage_gene_results.tsv',sep='\t')
# pathology signature: stage coefficient from global Braak model. Keep one Ensembl row per symbol.
ad=ad.dropna(subset=['symbol']).drop_duplicates('symbol').set_index('symbol')
ad_up=ad.sort_values('t_all' if 't_all' in ad else 'b_all',ascending=False).head(300).index.tolist()
ad_down=ad.sort_values('b_all').head(300).index.tolist()
pd.DataFrame({'direction':['AD_up']*len(ad_up)+['AD_down']*len(ad_down),'symbol':ad_up+ad_down}).to_csv(f'{OUT}/AD_300_gene_signature.tsv',sep='\t',index=False)

controls=[]; summaries=[]
for cellline,fn in [('DU145','GSE199800_oncoloop_du145_counts.csv.gz'),('LNCaP','GSE199800_oncoloop_lncap_counts.csv.gz')]:
    x=pd.read_csv(f'{DATA}/{fn}',sep=';',index_col=0)
    ids=x.index.astype(str).tolist(); arr=x.to_numpy(dtype=np.float64)
    # Simple total-count log2 CPM: each perturbed row has its own observed library total; no between-group pseudobulk mixing.
    lib=arr.sum(axis=1); logcpm=np.log2((arr+0.5)/(lib[:,None]+1)*1e6)
    dmso=np.array([i for i,s in enumerate(ids) if s=='DMSO_0_24'])
    # all perturbation groups ending in 24h, excluding vehicle-like controls
    groups={}
    for i,s in enumerate(ids):
        if s.endswith('_24') and not (s.startswith('DMSO_') or s.startswith('MOCK_')): groups.setdefault(s,[]).append(i)
    groups={k:v for k,v in groups.items() if len(v)>=2 and min(lib[v])>=100000}
    dm=logcpm[dmso].mean(axis=0)
    deltas={k:logcpm[v].mean(axis=0)-dm for k,v in groups.items()}
    # Map Entrez columns to a unique gene symbol, preferring highest mean expression for duplicate aliases.
    cols=x.columns.astype(str).tolist(); syms=[mp.get(c,{}).get('symbol','') for c in cols]
    symdf=pd.DataFrame({'symbol':syms,'col':np.arange(len(cols)),'mean':arr.mean(axis=0)})
    symdf=symdf[symdf.symbol.ne('')].sort_values('mean',ascending=False).drop_duplicates('symbol').set_index('symbol')
    up=[g for g in ad_up if g in symdf.index];dn=[g for g in ad_down if g in symdf.index]
    # A positive score means suppression of AD-up genes plus induction of AD-down genes.
    def scores(dv):
        return dv[symdf.loc[dn,'col'].values].mean()-dv[symdf.loc[up,'col'].values].mean()
    ct='Crizotinib_0.19_24'
    # empirical DMSO-only null from choosing 2 wells as a sham treatment.
    null=[]
    for ii in combinations(dmso,2):
        keep=np.ones(len(dmso),bool)
        positions=[list(dmso).index(i) for i in ii];keep[positions]=False
        dv=logcpm[list(ii)].mean(axis=0)-logcpm[dmso[keep]].mean(axis=0)
        null.append(scores(dv))
    null=np.array(null)
    cs=scores(deltas[ct]); p_emp=np.mean(null>=cs)
    allscores=np.array([scores(d) for d in deltas.values()])
    rank=int(np.sum(allscores>=cs))
    desc=np.sort(allscores)[::-1]
    percentile=100*np.mean(allscores<cs)
    # GLS direct transcript effect and empirical pair-null.
    gls_col=symdf.loc['GLS','col']; gls_delta=deltas[ct][gls_col]
    gls_null=[]
    for ii in combinations(dmso,2):
        keep=np.ones(len(dmso),bool); positions=[list(dmso).index(i) for i in ii];keep[positions]=False
        gls_null.append(logcpm[list(ii),gls_col].mean()-logcpm[dmso[keep],gls_col].mean())
    gls_null=np.array(gls_null)
    summaries.append({'cell_line':cellline,'n_samples':len(ids),'n_DMSO_24h':len(dmso),'n_nontreated_groups_24h':len(groups),
       'signature_genes_ADup':len(up),'signature_genes_ADdown':len(dn),'crizotinib_reversal_score':cs,
       'DMSO_pair_null_mean':null.mean(),'DMSO_pair_null_sd':null.std(ddof=1),'empirical_one_sided_p_DMSO_null':p_emp,
       'crizotinib_rank_of_n_groups':rank,'crizotinib_percentile':percentile,
       'GLS_mean_DMSO_log2CPM':logcpm[dmso,gls_col].mean(),'GLS_mean_crizotinib_log2CPM':logcpm[groups[ct],gls_col].mean(),
       'GLS_crizotinib_minus_DMSO_log2':gls_delta,'GLS_DMSO_pair_null_sd':gls_null.std(ddof=1),
       'GLS_empirical_p_at_least_as_extreme':np.mean(np.abs(gls_null)>=abs(gls_delta)),
       'crizotinib_library_median':float(np.median(lib[groups[ct]])),'DMSO_library_median':float(np.median(lib[dmso]))})
    # Save full ranked screen-level results.
    rr=pd.DataFrame({'group':list(deltas),'reversal_score':allscores})
    rr['is_crizotinib']=rr.group.eq(ct);rr.sort_values('reversal_score',ascending=False).to_csv(f'{OUT}/GSE199800_{cellline}_reversal_rank.tsv',sep='\t',index=False)
    summaries[-1].update({})
    print(cellline,'DMSO',len(dmso),'groups',len(groups),'sig genes',len(up),len(dn),'criz score',cs,'null sd',null.std(ddof=1),'p',p_emp,'rank',rank,'/',len(groups),'GLS delta',gls_delta,'GLS p',summaries[-1]['GLS_empirical_p_at_least_as_extreme'])
pd.DataFrame(summaries).to_csv(f'{OUT}/crizotinib_perturbation_summary.tsv',sep='\t',index=False)
print(pd.DataFrame(summaries).to_string(index=False))
