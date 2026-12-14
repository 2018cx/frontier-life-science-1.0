import pandas as pd, numpy as np, scipy.stats as st

si=pd.read_csv('sample_info.csv')[['DepMap_ID','stripped_cell_line_name','lineage','lineage_subtype','primary_disease']]
mel_ids=set(si[(si.lineage=='skin') & (si.lineage_subtype=='melanoma')].DepMap_ID)
print('melanoma models in sample_info:', len(mel_ids))

mut=pd.read_csv('mut_braf_nras_nf1.csv', dtype=str, low_memory=False).drop_duplicates(
    subset=['DepMap_ID','Hugo_Symbol','Protein_Change'])
def status(did):
    m=mut[mut.DepMap_ID==did]
    bp=m[m.Hugo_Symbol=='BRAF'].Protein_Change.fillna('')
    nq=m[m.Hugo_Symbol=='NRAS'].Protein_Change.fillna('').str.contains('Q61').any()
    nf=len(m[m.Hugo_Symbol=='NF1'])>0
    return pd.Series({'BRAF_V600':bp.str.contains('V600').any(),'BRAF_any':len(bp)>0,
                      'NRAS_Q61':bool(nq),'NF1_mut':nf})
st_tab=pd.DataFrame({'DepMap_ID':si.DepMap_ID.unique()})
st_tab=pd.concat([st_tab, st_tab.DepMap_ID.apply(status)],axis=1)

hdr=pd.read_csv('CRISPR_gene_effect.csv', nrows=0).columns.tolist()
core=['BRAF (673)','RAF1 (5894)','MAP2K1 (5604)','MAPK1 (5594)','NRAS (4893)','RPL23A (6147)','PSMA1 (5682)','AAMP (14)']
usecols=['DepMap_ID']+[c for c in core if c in hdr]
eff=pd.read_csv('CRISPR_gene_effect.csv', usecols=usecols).rename(columns=lambda c:c.split(' (')[0])

# genome-wide per-gene median within melanoma (chunked, memory-light)
sums=None; n_mod=0
for ch in pd.read_csv('CRISPR_gene_effect.csv', index_col=0, chunksize=120):
    ch=ch[ch.index.isin(mel_ids)]
    if not len(ch): continue
    sums=ch.sum(axis=0) if sums is None else sums.add(ch.sum(axis=0), fill_value=0)
    n_mod+=len(ch)
gw_med=(sums/n_mod).dropna()
print('genes ranked genome-wide:', len(gw_med), '| melanoma models contributing:', n_mod)
pct=(gw_med<gw_med['BRAF (673)']).mean()*100
print('BRAF median effect %.3f is at percentile %.1f (most-lethal end) among all genes in melanoma'%(gw_med['BRAF (673)'],pct))
ce=pd.read_csv('CRISPR_common_essentials.csv')['gene'].tolist()
ce_in=[g for g in gw_med.index if g in set(ce)]
print('common-essential reference genes matched:', len(ce_in), '| their median CERES in melanoma: %.3f'%gw_med[ce_in].median())

d=si[si.DepMap_ID.isin(mel_ids)].merge(st_tab,on='DepMap_ID').merge(eff,on='DepMap_ID',how='inner')
def grp(r):
    if r.BRAF_V600: return 'BRAF_V600'
    if r.BRAF_any: return 'BRAF_other'
    if r.NRAS_Q61: return 'NRAS_Q61'
    if not (r.BRAF_any or r.NRAS_Q61 or r.NF1_mut): return 'triple_WT'
    return 'other'
d['group']=d.apply(grp,axis=1)
def rbc(x,y):
    x=np.asarray(x); y=np.asarray(y)
    gt=((x[:,None]-y[None,:])>0).sum(); lt=((x[:,None]-y[None,:])<0).sum()
    return (gt-lt)/(len(x)*len(y)), st.mannwhitneyu(x,y).pvalue
rows=[]
for g,sub in d.groupby('group'):
    rows.append([g,len(sub),sub.BRAF.median(),sub.BRAF.quantile(.25),sub.BRAF.quantile(.75),
                 (sub.BRAF<=-0.5).mean(),(sub.BRAF<=-1).mean()])
tab=pd.DataFrame(rows,columns=['group','n','CERES_median','Q1','Q3','frac<=-0.5','frac<=-1']).sort_values('CERES_median')
print('\n== BRAF CRISPR CERES by melanoma group (0=non-targeting guide median) ==')
print(tab.to_string(index=False, float_format=lambda x:f'{x:.3f}'))
v=d[d.group=='BRAF_V600'].BRAF; w=d[d.group=='triple_WT'].BRAF; q=d[d.group=='NRAS_Q61'].BRAF
r1,p1=rbc(v,w); r2,p2=rbc(v,q)
print('\nV600 vs triple-WT: median %.2f vs %.2f | MWU p=%.2e | rank-biserial=%.3f'%(v.median(),w.median(),p1,r1))
print('V600 vs NRAS-Q61:  median %.2f vs %.2f | MWU p=%.2e | rank-biserial=%.3f'%(v.median(),q.median(),p2,r2))
print('\ncontrol/reference medians across melanoma:')
for g in ['RPL23A','PSMA1','AAMP','RAF1','MAP2K1','NRAS']:
    print(' %-8s %.3f'%(g,d[g].median()))
print('\nRAF1 median by group:'); print(d.groupby('group').RAF1.median().sort_values().round(3).to_string())
allm=si.merge(st_tab,on='DepMap_ID').merge(eff,on='DepMap_ID',how='inner')
pv=allm[allm.BRAF_V600].BRAF; pw=allm[(~allm.BRAF_any)&(~allm.NRAS_Q61)].BRAF
r3,p3=rbc(pv,pw)
print('\nPAN-CANCER: V600 n=%d median %.2f vs BRAF/NRAS-WT n=%d median %.2f | p=%.2e rbc=%.3f'%(len(pv),pv.median(),len(pw),pw.median(),p3,r3))
d.to_csv('/app/analysis/results/melanoma_depmap_joined.csv',index=False)
tab.to_csv('/app/analysis/results/braf_dependency_by_group.csv',index=False)
gw_med.to_csv('/app/analysis/results/genewide_median_effect_melanoma.csv')
