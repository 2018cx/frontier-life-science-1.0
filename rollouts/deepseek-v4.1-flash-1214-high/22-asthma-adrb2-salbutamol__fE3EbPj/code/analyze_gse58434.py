import gzip, re, math, json
import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
base='/app/analysis/data'

def read_series_meta(gse):
    path=f'{base}/{gse}_series_matrix.txt.gz'
    rows={}
    with gzip.open(path,'rt',errors='replace') as f:
        for line in f:
            if line.startswith('!Sample_'):
                vals=line.rstrip('\n').split('\t')
                key=vals[0].lstrip('!')
                vals=[v.strip('"') for v in vals[1:]]
                rows.setdefault(key,[]).append(vals)
    titles=rows['Sample_title'][0]
    n=len(titles)
    meta=[{'title':titles[i],'gsm':rows['Sample_geo_accession'][0][i]} for i in range(n)]
    for key in ['Sample_characteristics_ch1','Sample_treatment_protocol_ch1']:
        for vals in rows.get(key,[]):
            for i,v in enumerate(vals):
                if ':' in v:
                    k,val=v.split(':',1); meta[i][k.strip().lower()]=val.strip()
                elif key=='Sample_treatment_protocol_ch1':
                    meta[i]['treatment_protocol']=v
    return meta

# Parse GSE58434 FPKM matrix
with gzip.open(f'{base}/GSE58434_fpkm.gz','rt') as f:
    hdr=f.readline().rstrip('\n').split('\t')
    sample_cols=hdr[33:]
    genes=[]; expr=[]
    for line in f:
        a=line.rstrip('\n').split('\t')
        g=a[4]
        genes.append(g)
        expr.append([float(x) if x not in ('','-','NA') else np.nan for x in a[33:]])
E=np.array(expr,dtype=float)
meta=read_series_meta('GSE58434')
bytitle={m['title']:m for m in meta}
# Assign treatment & donor mapping using metadata
S=[]; D=[]; T=[]; Dis=[]
for c in sample_cols:
    m=bytitle.get(c,{})
    S.append(c); D.append(m.get('donor')); T.append(m.get('treatment')); Dis.append(m.get('disease'))
print('GSE58434 samples',len(sample_cols),'genes',len(genes),'unique donors',len(set(D)))
from collections import Counter
print('Treatment counts',Counter(T)); print('Disease counts',Counter(Dis))
# Map each donor and treatment
donors=sorted(set(x for x in D if x))
kept=[]
for d in donors:
    bi=[i for i in range(len(S)) if D[i]==d and T[i]=='Baseline']
    ai=[i for i in range(len(S)) if D[i]==d and T[i]=='Albuterol']
    vi=[i for i in range(len(S)) if D[i]==d and T[i]=='Vitamin-D']
    if len(bi)==1 and len(ai)==1:
        kept.append((d,bi[0],ai[0],vi[0] if len(vi)==1 else None,Dis[bi[0]]))
print('Paired baseline/albuterol donors',len(kept),Counter(x[4] for x in kept))
B=np.column_stack([E[:,x[1]] for x in kept]); A=np.column_stack([E[:,x[2]] for x in kept])
V=np.column_stack([E[:,x[3]] for x in kept if x[3] is not None])
# expressed filter: >=1 FPKM in at least 8 of 17 baseline and 8 of 17 albuterol, finite
mask=np.isfinite(B).all(axis=1)&np.isfinite(A).all(axis=1)&(np.sum(B>=1,axis=1)>=8)&(np.sum(A>=1,axis=1)>=8)
idx=np.where(mask)[0]
print('expressed tested genes',len(idx))
# paired log2FC with pseudocount 0.1, plus raw paired ratios for specific receptors
lfc=np.log2(A[idx]+0.1)-np.log2(B[idx]+0.1)
tstat,pval=stats.ttest_1samp(lfc,0,axis=1)
# Wilcoxon signed-rank per gene
wstat=[stats.wilcoxon(lfc[k],zero_method='wilcox') for k in range(lfc.shape[0])]
wp=np.array([x.pvalue for x in wstat])
fdr=multipletests(pval,method='fdr_bh')[1]
fdr_w=multipletests(wp,method='fdr_bh')[1]
meanl=lfc.mean(axis=1); medl=np.median(lfc,axis=1)
res=[]
for k,i in enumerate(idx):
    res.append({'gene':genes[i],'mean_log2fc':float(meanl[k]),'median_log2fc':float(medl[k]),'t':float(tstat[k]),'p':float(pval[k]),'fdr':float(fdr[k]),'wilcoxon_p':float(wp[k]),'wilcoxon_fdr':float(fdr_w[k]),'baseline_median':float(np.median(B[i])),'alb_median':float(np.median(A[i])),'n_up':int(np.sum(lfc[k]>0)),'n_down':int(np.sum(lfc[k]<0))})
res.sort(key=lambda x:x['p'])
with open('/app/analysis/output/GSE58434_albuterol_gene_stats.json','w') as f: json.dump(res,f,indent=2)
print('\nTop 25 up')
for x in sorted(res,key=lambda z:z['mean_log2fc'],reverse=True)[:5]: print(x)
print('\nTop 25 down')
for x in sorted(res,key=lambda z:z['mean_log2fc'])[:5]: print(x)
print('\nTop 30 by p')
for x in res[:10]: print(x)
# Specific genes not necessarily expressed filter
sym={g:i for i,g in enumerate(genes)}
print('\nSpecific receptor/marker genes')
for g in ['ADRB2','ADRB1','ADRB3','CHRM3','ADRA1A','ADRA1B','ADRA1D','RGS2','ACTA2','MYH11','MYLK','CALD1','KCNMA1','PDE4B','PDE4D','NR4A1','NR4A2','NR4A3','DUSP1','SPRY2','KLF4','FKBP5','CREB1','GNA12','RHOA','ROCK1','ROCK2','PTGS2']:
    if g not in sym: continue
    i=sym[g]
    if np.isfinite(B[i]).all() and np.isfinite(A[i]).all():
        d=np.log2(A[i]+0.1)-np.log2(B[i]+0.1)
        tt=stats.ttest_1samp(d,0).statistic; pp=stats.ttest_1samp(d,0).pvalue
        ww=stats.wilcoxon(d,zero_method='wilcox').pvalue
        print(g,'B_med',round(float(np.median(B[i])),3),'A_med',round(float(np.median(A[i])),3),'mean_lfc',round(float(d.mean()),3),'median_lfc',round(float(np.median(d)),3),'up/down',int((d>0).sum()),int((d<0).sum()),'p',f'{pp:.3g}','wilcox_p',f'{ww:.3g}')
# Vitamin D negative treatment effect: compute paired logFC for baseline vs vitD, compare albuterol logFC
common_v=[x for x in kept if x[3] is not None]
Vb=np.column_stack([E[:,x[1]] for x in common_v]); Vv=np.column_stack([E[:,x[3]] for x in common_v])
mask2=np.isfinite(Vb).all(axis=1)&np.isfinite(Vv).all(axis=1)&(np.sum(Vb>=1,axis=1)>=8)&(np.sum(Vv>=1,axis=1)>=8)
# intersect with albuterol tested
m_global=np.zeros(len(genes),bool); m_global[idx]=True
mask2=mask2&m_global
# Albuterol only on donors that also have Vitamin-D pairs
abal=np.column_stack([E[:,x[2]] for x in common_v]); bbal=np.column_stack([E[:,x[1]] for x in common_v])
lfc_alb=np.log2(abal[mask2]+0.1)-np.log2(bbal[mask2]+0.1)
lfc_vit=np.log2(Vv[mask2]+0.1)-np.log2(Vb[mask2]+0.1)
r=np.corrcoef(lfc_alb.ravel(),lfc_vit.ravel())[0,1]
print('\nPaired albuterol vs vitaminD response correlation',round(float(r),4),'genes',int(mask2.sum()))
# top gene concordance comparisons
ra=res[:200]; rv=sorted([{'gene':genes[i],'mean':float(v)} for i,v in zip(np.where(mask2)[0],lfc_vit.mean(axis=1))],key=lambda x:x['mean'],reverse=True)
# Actually get vitD pvals and FDR
vt,vp=stats.ttest_1samp(lfc_vit,0,axis=1); vf=multipletests(vp,method='fdr_bh')[1]
# correlation restricted to each top±200 by absolute effect
up_alb=set(x['gene'] for x in sorted(res,key=lambda z:z['mean_log2fc'],reverse=True)[:200])
dn_alb=set(x['gene'] for x in sorted(res,key=lambda z:z['mean_log2fc'])[:200])
vstat=sorted([{'gene':genes[i],'mean':float(vt[k]),'mean_lfc':float(lfc_vit[k].mean()),'p':float(vp[k])} for k,i in enumerate(np.where(mask2)[0])],key=lambda x:x['mean'],reverse=True)
up_v=set(x['gene'] for x in vstat[:200]); dn_v=set(x['gene'] for x in vstat[-200:])
print('Top200 direction overlap up',len(up_alb&up_v),'down',len(dn_alb&dn_v),'cross',len(up_alb&dn_v))
# Save a compact table
with open('/app/analysis/output/GSE58434_specific_genes.json','w') as f: json.dump({'paired_donors':len(kept),'tested_genes':len(idx),'top_up':sorted(res,key=lambda z:z['mean_log2fc'],reverse=True)[:100],'top_down':sorted(res,key=lambda z:z['mean_log2fc'])[:100],'vitD_corr':float(r),'top200_overlap':{'up':len(up_alb&up_v),'down':len(dn_alb&dn_v)}},f,indent=2)
