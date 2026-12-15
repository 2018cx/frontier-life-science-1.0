import json, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
design=json.load(open('raw/gemma/GSE286915_design.json'))['data']
fmap={}
for f in design['experimentalFactors']:
    for v in f.get('values',[]): fmap[v['id']]=(f['name'],v['summary'])
bm={}
for a in design['bioMaterialAssignments']:
    labs={}
    for fid in a['factorValueIds']:
        if fid in fmap: labs.setdefault(fmap[fid][0],[]).append(fmap[fid][1])
    bm[a['bioMaterialName']]=labs
samp=json.load(open('raw/gemma/GSE286915_samples.json'))['data']
a2b={s['name']:s['sample']['name'] for s in samp if s.get('sample')}
df=pd.read_csv('raw/gemma/GSE286915_processed.tsv', sep='\t', comment='#', low_memory=False)
cols=[c for c in df.columns if '___' in c or 'BioAssayId' in c]
mat=df[cols].apply(pd.to_numeric, errors='coerce'); mat.index=df['GeneSymbol'].astype(str)
gmat=mat.groupby(mat.index).mean()
def label_of(col):
    bn=col.split('___')[0].split('Name=')[-1]
    if bn not in bm:
        bn=a2b.get(col, bn)
    return bm.get(bn,{}).get('treatment',['?'])[0]
labels={c:label_of(c) for c in cols}
from collections import Counter
print(Counter(labels.values()))
def grp(sub): return [c for c in cols if labels[c]==sub]
groups={l:grp(l) for l in set(labels.values())}
nos2=gmat.loc['Nos2'] if 'Nos2' in gmat.index else gmat.loc[[i for i in gmat.index if str(i).lower()=='nos2'][0]]
print('\nNos2 group means (log2-ish scale):')
for l,c in groups.items(): print('  %-80s n=%d mean=%.3f'%(l,len(c),nos2[c].mean()))
veh=[l for l in groups if 'reference' in l][0]
ifng=[l for l in groups if l.startswith('interferon') and 'NG' not in l][0]
lnma=[l for l in groups if l.startswith('NG-methyl')][0]
both=[l for l in groups if 'interferon' in l and 'NG' in l][0]
def tt(a,b,g=gmat):
    x=g[groups[a]]; y=g[groups[b]]
    t=stats.ttest_ind(y,x,axis=1,equal_var=False,nan_policy='omit')
    p=np.where(np.isnan(t.pvalue),1,t.pvalue)
    return (y.mean(axis=1)-x.mean(axis=1)), p
d_ifng,p_ifng=tt(veh,ifng)
d_lnboth,p_both=tt(ifng,both)
q_ifng=multipletests(p_ifng,method='fdr_bh')[1]
q_both=multipletests(p_both,method='fdr_bh')[1]
print('\nNos2: IFNgamma vs vehicle delta=%.3f p=%.3g'%(d_ifng['Nos2'], p_ifng[list(gmat.index).index('Nos2')]))
print('Nos2: +L-NMA(IFNg) vs IFNg delta=%.3f p=%.3g (enzyme inhibitor should NOT silence transcript)'%(d_lnboth['Nos2'], p_both[list(gmat.index).index('Nos2')]))
up=set(gmat.index[(p_ifng<0.01)&(d_ifng>0.75)])
dn=set(gmat.index[(p_ifng<0.01)&(d_ifng<-0.75)])
print('\nIFNg-responsive genes (raw p<0.01, |log2FC|>0.75): up=%d down=%d'%(len(up),len(dn)))
# rescue: IFNgamma-up genes reversed by L-NMA in combo
resc=[g for g in up if g in d_lnboth.index and d_lnboth[g]< -0.5 and p_both[list(gmat.index).index(g)]<0.1]
print('IFNg-up genes reversed (delta< -0.5, p<0.1) by adding L-NMA:', len(resc), resc[:25])
# sign-test control across ALL IFNg-up genes
sub_idx=[list(gmat.index).index(g) for g in up]
deltas=d_lnboth.iloc[sub_idx].dropna()
neg=int((deltas<0).sum()); tot=len(deltas)
bt=stats.binomtest(neg, tot, 0.5, alternative='greater')
print('sign test on %d IFNg-up genes: %d down after L-NMA (%.1f%%), binomial p=%.3g, median delta=%.3f'%(tot,neg,100*neg/tot,bt.pvalue,float(deltas.median())))
# save
out={'group_means':{l:float(nos2[c].mean()) for l,c in groups.items()},
 'ifng_vs_veh_nos2':[float(d_ifng['Nos2']),float(p_ifng[list(gmat.index).index('Nos2')])],
 'both_vs_ifng_nos2':[float(d_lnboth['Nos2']),float(p_both[list(gmat.index).index('Nos2')])],
 'n_ifng_up_FDR05_FC2':len(up),'n_rescued':len(resc),'rescued':resc[:100]}
json.dump(out, open('results/GSE286915_nos2.json','w'), indent=1)
