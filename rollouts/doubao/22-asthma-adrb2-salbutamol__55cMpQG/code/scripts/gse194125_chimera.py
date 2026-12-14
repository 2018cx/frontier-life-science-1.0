import gzip, re
import numpy as np, pandas as pd
from scipy import stats
RAW='/app/data/raw/geo'; OUT='/app/analysis/tables'

with gzip.open(f'{RAW}/GSE194125_series_matrix.txt.gz','rt') as f:
    lines=[l.rstrip('\n') for l in f if l.startswith('!Sample_')]
titles=re.findall(r'"([^"]+)"', next(l for l in lines if l.startswith('!Sample_title')))
ch=[l for l in lines if l.startswith('!Sample_characteristics_ch1')]
t1=re.findall(r'treatment 1: ([^"]+)', ch[1]); t2=re.findall(r'treatment 2: ([^"]+)', ch[2])
cond=re.findall(r'experimental condition: ([^"]+)', ch[3]); batch=re.findall(r'experiment_id: ([^"]+)', ch[4])
meta=pd.DataFrame({'sample':titles,'t1':t1,'t2':t2,'condition':cond,'batch':batch})
print(meta.groupby(['t1','t2']).size().to_string()); print()

norm=pd.read_csv(f'{RAW}/GSE194125_Normalized_counts_from_DESeq2_model_updated.txt.gz', sep='\t').set_index(titles[0].split()[0] if False else 'gene') if False else None
norm=pd.read_csv(f'{RAW}/GSE194125_Normalized_counts_from_DESeq2_model_updated.txt.gz', sep=None, engine='python')
norm=norm.set_index(norm.columns[0]); norm.index.name='gene'
assert list(norm.columns)==titles

def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); q=np.empty(n); prev=1
    for r in range(n,0,-1):
        i=o[r-1]; prev=min(prev,p[i]*n/r); q[i]=prev
    return np.minimum(q,1)

def de(groupA, groupB, min_norm=10):
    a=norm[groupA]; b=norm[groupB]
    la=np.log2(a.values+1); lb=np.log2(b.values+1)
    fc=la.mean(1)-lb.mean(1)
    t,p=stats.ttest_ind(la.T, lb.T, equal_var=False)
    r=pd.DataFrame({'gene':norm.index,'log2FC':fc,'meanA':a.mean(1).values,'meanB':b.mean(1).values,'p':p})
    r=r[(r.meanA>=min_norm)|(r.meanB>=min_norm)].copy(); r['FDR']=bh(r.p.values)
    return r.sort_values('p').reset_index(drop=True)

def cols(pred): return meta.loc[pred(meta),'sample'].tolist()
nt_inf = cols(lambda d:(d.t1=='Non-transduced')&(d.t2=='IFNγ/IL1β'))
nt_lb  = cols(lambda d:(d.t1=='Non-transduced')&(d.t2=='IFNγ/IL1β+LB'))
nt_cno = cols(lambda d:(d.t1=='Non-transduced')&(d.t2=='IFNγ/IL1β+CNO'))
b2_off = cols(lambda d:(d.t1=='DREADD-β2AR')&(d.t2=='IFNγ/IL1β'))
b2_on  = cols(lambda d:(d.t1=='DREADD-β2AR')&(d.t2=='IFNγ/IL1β+CNO'))
g65_off= cols(lambda d:(d.t1=='DREADD-GPR65')&(d.t2=='IFNγ/IL1β'))
g65_on = cols(lambda d:(d.t1=='DREADD-GPR65')&(d.t2=='IFNγ/IL1β+CNO'))
g109_off=cols(lambda d:(d.t1=='DREADD-GPR109A')&(d.t2=='IFNγ/IL1β'))
g109_on =cols(lambda d:(d.t1=='DREADD-GPR109A')&(d.t2=='IFNγ/IL1β+CNO'))
print('group sizes:', {k:len(v) for k,v in [('nt_inf',nt_inf),('nt_lb',nt_lb),('nt_cno',nt_cno),('b2_off',b2_off),('b2_on',b2_on),('g65_on',g65_on),('g109_on',g109_on)]})

# receptor expression in HMC3 (normalized counts)
for g in ['ADRB2','ADRB1','ADRB3','GPR65','HCAR2']:
    if g in norm.index: print(g, 'mean normalized count across HMC3 =', round(float(norm.loc[g].mean()),2))

r_lb  = de(nt_lb,  nt_inf)
r_b2  = de(b2_on,  b2_off)
r_cno = de(nt_cno, nt_inf)
r_g65 = de(g65_on, g65_off)
r_g109= de(g109_on,g109_off)
for nm,r in [('LB_vs_inflamed',r_lb),('b2DREADD_CNO_vs_off',r_b2),('CNO_only_negative',r_cno),('GPR65',r_g65),('GPR109A',r_g109)]:
    r.to_csv(f'{OUT}/GSE194125_{nm}.csv', index=False)
    print(f"\n== {nm}: n tested={len(r)}, FDR<0.05={(r.FDR<0.05).sum()}, median|log2FC|={r.log2FC.abs().median():.4f}")
    print(r.head(8).to_string(index=False))

# genome-wide signature concordance
merged=r_lb[['gene','log2FC']].merge(r_b2[['gene','log2FC']],on='gene',suffixes=('_LB','_b2DREADD'))\
       .merge(r_cno[['gene','log2FC']].rename(columns={'log2FC':'log2FC_CNO'}),on='gene')\
       .merge(r_g109[['gene','log2FC']].rename(columns={'log2FC':'log2FC_GPR109A'}),on='gene')
for a,b in [('log2FC_LB','log2FC_b2DREADD'),('log2FC_LB','log2FC_CNO'),('log2FC_LB','log2FC_GPR109A'),('log2FC_b2DREADD','log2FC_GPR109A')]:
    rho=stats.spearmanr(merged[a],merged[b]); pear=stats.pearsonr(merged[a],merged[b])
    print(f'{a} vs {b}: Spearman rho={rho.statistic:+.3f} p={rho.pvalue:.1e}  Pearson r={pear.statistic:+.3f}')
merged.to_csv(f'{OUT}/GSE194125_signature_concordance.csv', index=False)
# prespecified panel behavior
print('\nPanel log2FC (LB vs inflamed; b2DREADD on vs off; CNO control):')
pan=merged.merge(r_g65[['gene','log2FC']].rename(columns={'log2FC':'log2FC_GPR65'}),on='gene')
for g in ['RGS2','CRISPLD2','NR4A1','NR4A2','NR4A3','DUSP1','PDE4B','IL6','TNF','IL1B','CCL2']:
    h=pan[pan.gene==g]
    if len(h): print(g, {c:round(float(h.iloc[0][c]),3) for c in ['log2FC_LB','log2FC_b2DREADD','log2FC_CNO','log2FC_GPR65','log2FC_GPR109A']})
