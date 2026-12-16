import pandas as pd, numpy as np, json
from pathlib import Path
from scipy.stats import spearmanr
P=Path('/app/analysis/data/GSE167334_exp_counts_table.tsv.gz'); O=Path('/app/analysis/results'); O.mkdir(exist_ok=True)
df=pd.read_csv(P,sep='\t'); df.columns=[x.strip('"') for x in df.columns]; df['Gene']=df.Gene.str.strip('"')
rng=np.random.default_rng(20261216)
conds=['sars2','hku5','mers','rcVSV','t1015n','emcv','iav']
allres={}
for cond in conds:
    cols=[c for c in df if c.startswith('exp_'+cond+'_')]
    mock=[c for c in df if c.startswith('exp_mock_')]
    t=df[cols].sum(axis=1).astype(float); m=df[mock].sum(axis=1).astype(float)
    active=(t+m)>=10
    scale=np.median(m[active]/t[active])
    effect=np.log2((t*scale+0.5)/(m+0.5)); effect-=np.median(effect[active])
    z=pd.DataFrame({'guide':df.sgRNA,'gene':df.Gene,'treat':t,'mock':m,'effect':effect}); z=z[(t+m)>=10]
    gs=[]
    for g,x in z.groupby('gene'):
        v=x.effect.to_numpy(); score=np.mean(np.sort(v)[1:-1]) if len(v)>=4 else np.mean(v)
        gs.append([g,len(v),score,np.mean(v<0),np.std(v,ddof=1) if len(v)>1 else np.nan])
    gs=pd.DataFrame(gs,columns=['gene','n','score','frac_negative','sd'])
    gvals=gs.score.to_numpy(); vals=z.effect.to_numpy(); null=np.empty(30000)
    for i in range(len(null)):
        # random same-sized gene pseudo-set drawn without replacement from guide effects
        v=rng.choice(vals,3,replace=False); s=np.sort(v); null[i]=np.mean(s[1:-1])
    row=gs[gs.gene=='AAK1'].iloc[0]
    p_down=(1+(null<=row.score).sum())/(len(null)+1); p_up=(1+(null>=row.score).sum())/(len(null)+1)
    res={'gene':'AAK1','n':int(row.n),'score':float(row.score),'frac_negative':float(row.frac_negative),'percentile':float((gvals<=row.score).mean()),'p_vs_random_guides_down':float(p_down),'p_vs_random_guides_up':float(p_up)}
    # compare AAK1 guide vectors with all other genes, leave-one-guide-out Spearman
    av=z[z.gene=='AAK1'].effect.to_numpy(); corr=[]
    for g,x in z.groupby('gene'):
        if g=='AAK1' or len(x)!=len(av): continue
        rho=spearmanr(av,x.effect).statistic
        if np.isfinite(rho): corr.append((g,rho))
    corr=sorted(corr,key=lambda q:q[1],reverse=True)
    res['n_correlated_genes']=len(corr); res['top_guide_pattern_corr']=corr[:10]
    allres[cond]=res
    gs.sort_values('score').to_csv(O/f'GSE167334_{cond}_scores.csv',index=False)
    z.to_csv(O/f'GSE167334_{cond}_guides.csv',index=False)
    print(cond,res)
(O/'GSE167334_summary.json').write_text(json.dumps(allres,indent=2))
