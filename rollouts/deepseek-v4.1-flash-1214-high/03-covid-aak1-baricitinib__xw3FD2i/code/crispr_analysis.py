import pandas as pd, numpy as np, gzip, json
from scipy.stats import rankdata

def read_mat(path):
    with gzip.open(path,'rt') as f:
        return pd.read_csv(f,sep='\t')

def analyze(path, groups, name):
    df=read_mat(path)
    sgcols=[c for c in df.columns if c.startswith('Sample')]
    # raw library sizes
    lib=df[sgcols].sum()
    # normalize per guide to CPM (counts per 10m)
    norm=df[sgcols].div(lib)*1e6
    # per-gene robust guide-level score: mean(log2(cpm + pseudocount 0.5)); then paired difference per replicate
    # For HEK: Sample1 T0, Sample2 infected, Sample3 uninfected
    # H23: Sample4/5/6 T0, Sample7/8/9 infected, Sample10/11/12 uninfected
    cpm=norm
    out=[]
    for gene,sub in df.assign(**{f'cpm_{i}':cpm[i] for i in sgcols}).groupby('Gene',dropna=False):
        # require >=3 guides? print guide count
        g=sub
        rec={'Gene':gene,'n_guides':len(g)}
        for c in sgcols:
            rec['median_'+c]=np.median(g['cpm_'+c])
            rec['mean_'+c]=np.mean(g['cpm_'+c])
        out.append(rec)
    res=pd.DataFrame(out)
    # log fold change using pseudocount 0.5 for each sample
    for c in sgcols:
        res['log2_'+c]=np.log2((res['median_'+c]+0.5)/(res['median_'+groups['T0'][0]]+0.5))
    # in H23 infected vs uninfected per replicate (7 vs10, 8 vs11,9 vs12), and vs T0 median of 4,5,6
    if name=='H23':
        pairs=[('Sample 7','Sample 10'),('Sample 8','Sample 11'),('Sample 9','Sample 12')]
        for a,b in pairs:
            res[f'log2_{a}_over_{b}']=np.log2((res['median_'+a]+0.5)/(res['median_'+b]+0.5))
        res['infected_vs_uninfected_log2_mean']=res[[f'log2_{a}_over_{b}' for a,b in pairs]].mean(axis=1)
        res['infected_vs_T0_log2']=np.log2((res[['median_'+x for x in groups['INF']]].mean(axis=1)+0.5)/(res[['median_'+x for x in groups['T0']]].mean(axis=1)+0.5))
        res['uninfected_vs_T0_log2']=np.log2((res[['median_'+x for x in groups['UNINF']]].mean(axis=1)+0.5)/(res[['median_'+x for x in groups['T0']]].mean(axis=1)+0.5))
    if name=='HEK':
        res['infected_vs_uninfected_log2']=np.log2((res['median_Sample 2']+0.5)/(res['median_Sample 3']+0.5))
        res['infected_vs_T0_log2']=np.log2((res['median_Sample 2']+0.5)/(res['median_Sample 1']+0.5))
        res['uninfected_vs_T0_log2']=np.log2((res['median_Sample 3']+0.5)/(res['median_Sample 1']+0.5))
    # Rank depletion: lower score (more depleted) more negative; assign percentile of score across genes
    score_col='infected_vs_uninfected_log2_mean' if name=='H23' else 'infected_vs_uninfected_log2'
    res['rank_depletion']=res[score_col].rank(method='average')/len(res)
    res['zscore']=(res[score_col]-res[score_col].median())/(1.4826*np.median(np.abs(res[score_col]-res[score_col].median())))
    res.to_csv(f'/app/analysis/out/{name}_gene_scores.csv',index=False)
    print('\n',name,'guides',len(df),'genes',len(res),'library sizes',lib.to_dict())
    for G in ['AAK1','ACE2','TMPRSS2','NRAS','KAT5','HTR3E','GNL3L']:
        x=res[res.Gene==G]
        if len(x):
            print(G,x[['n_guides','median_Sample 1' if name=='HEK' else 'median_Sample 4',score_col,'zscore','rank_depletion']].to_dict('records')[0])
        else: print(G,'ABSENT')
    # top 15 infected depleted
    print('Top depleted:',res.nsmallest(15,score_col)[['Gene','n_guides',score_col,'rank_depletion']].to_dict('records'))
    print('Top enriched:',res.nlargest(15,score_col)[['Gene','n_guides',score_col,'rank_depletion']].to_dict('records'))
    return res

# group definitions adjusted to actual sample columns
h23=analyze('/app/analysis/raw/GSE335103_H23_Raw_read_counts_matrix.txt.gz',{'T0':['Sample 4','Sample 5','Sample 6'],'INF':['Sample 7','Sample 8','Sample 9'],'UNINF':['Sample 10','Sample 11','Sample 12']},'H23')
hek=analyze('/app/analysis/raw/GSE335103_HEK293T_Raw_read_counts_matrix.txt.gz',{'T0':['Sample 1'],'INF':['Sample 2'],'UNINF':['Sample 3']},'HEK')
