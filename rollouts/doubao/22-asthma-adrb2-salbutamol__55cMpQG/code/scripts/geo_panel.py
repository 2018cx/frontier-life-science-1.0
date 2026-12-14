import gzip, re
import numpy as np, pandas as pd
from scipy import stats
RAW='/app/data/raw/geo'; OUT='/app/analysis/tables'
PANEL=['ADRB2','ADRB1','ADRB3','RGS2','CRISPLD2','NR4A1','NR4A2','NR4A3','DUSP1',
       'PDE4B','PDE4D','IL6','FKBP5','TSC22D3','KCNMA1','ACTG2','MYH11','CNN1','TAGLN']

def bh(p):
    p=np.asarray(p,float); ok=~np.isnan(p); q=np.full(len(p),np.nan); n=ok.sum()
    idx=np.where(ok)[0]; o=idx[np.argsort(p[idx])]; prev=1.0
    for rank in range(n,0,-1):
        i=o[rank-1]; prev=min(prev,p[i]*n/rank); q[i]=prev
    return np.minimum(q,1.0)

def paired(piv, meta, a, b):
    rows=[]
    for dn in sorted(meta.donor.unique()):
        sa=meta[(meta.donor==dn)&(meta.treat==a)].smp.tolist()
        sb=meta[(meta.donor==dn)&(meta.treat==b)].smp.tolist()
        if sa and sb: rows.append((piv[sa].mean(axis=1), piv[sb].mean(axis=1)))
    A=np.log2(np.vstack([x[0] for x in rows]).T+1); B=np.log2(np.vstack([x[1] for x in rows]).T+1)
    D=A-B; n=D.shape[1]; meanD=D.mean(1); sd=D.std(1,ddof=1)
    with np.errstate(invalid='ignore',divide='ignore'):
        t=np.where(sd>0, meanD/(sd/np.sqrt(n)), np.nan)
    p_t=2*stats.t.sf(np.abs(t),n-1)
    p_w=np.full(D.shape[0],np.nan)
    for i in range(D.shape[0]):
        if np.all(D[i]==D[i][0]) is False and np.any(D[i]!=0):
            try: p_w[i]=stats.wilcoxon(D[i]).pvalue
            except Exception: pass
    fa=np.power(2,A.mean(1))-1; fb=np.power(2,B.mean(1))-1
    r=pd.DataFrame({'gene':piv.index,'n':n,'log2FC':meanD,'FPKM_a':fa,'FPKM_b':fb,'p_ttest':p_t,'p_wilcox':p_w})
    r=r[(r.FPKM_a>=1)|(r.FPKM_b>=1)].copy(); r['FDR_ttest']=bh(r.p_ttest.values)
    return r.sort_values('p_ttest').reset_index(drop=True)

# GSE52778
d1=pd.read_csv(f'{RAW}/GSE52778_FPKM.txt.gz', sep=None, engine='python').set_index('gene_short_name')
ll=[c for c in d1.columns if re.fullmatch(r'(Dex|Alb|Untreated|Alb_Dex)_LL\d+', c)]
m1=[]
for c in ll:
    k=int(c.split('LL')[1]); m1.append((c,(k-1)//4+1,['Untreated','Dex','Alb','Alb_Dex'][(k-1)%4]))
m1=pd.DataFrame(m1,columns=['smp','donor','treat']); piv1=d1[ll].astype(float)
r1=paired(piv1,m1,'Alb','Untreated'); r1.to_csv(f'{OUT}/GSE52778_DE_robust.csv',index=False)
# GSE58434
d2=pd.read_csv(f'{RAW}/GSE58434_FPKM.txt.gz', sep='\t').set_index('gene_short_name')
with gzip.open(f'{RAW}/GSE58434_series_matrix.txt.gz','rt') as f:
    lines=[l.rstrip('\n') for l in f if l.startswith('!Sample_')]
acc=re.findall(r'"(S-\d+)"', next(l for l in lines if l.startswith('!Sample_title')))
ch=[l for l in lines if l.startswith('!Sample_characteristics_ch1')]
m2=pd.DataFrame({'smp':acc,'disease':re.findall(r'disease: ([^"]+)',ch[0]),
                 'treat':re.findall(r'treatment: ([^"]+)',ch[1]),'donor':re.findall(r'donor: ([^"]+)',ch[2])})
smp=[c for c in d2.columns if c in set(m2.smp)]; piv2=d2[smp].astype(float)
r2=paired(piv2,m2,'Albuterol','Baseline'); r2.to_csv(f'{OUT}/GSE58434_DE_robust.csv',index=False)
r2c=paired(piv2,m2[m2.disease=='Control'],'Albuterol','Baseline')
r2a=paired(piv2,m2[m2.disease=='Asthma'],'Albuterol','Baseline')

print('dataset, gene, n, log2FC(alb-base), FPKM_base, FPKM_alb, p_ttest, FDR, p_wilcox')
for name,r,colb,cola in [('GSE52778',r1,'FPKM_b','FPKM_a'),('GSE58434',r2,'FPKM_b','FPKM_a')]:
    for g in PANEL:
        h=r[r.gene==g]
        if len(h):
            h=h.iloc[0]; print(f"{name},{g},{int(h.n)},{h.log2FC:+.3f},{h[colb]:.3f},{h[cola]:.3f},{h.p_ttest:.2e},{h.FDR_ttest:.3f},{h.p_wilcox:.2e}")
print('\nGSE58434 Control-stratified panel:')
for g in ['RGS2','CRISPLD2','IL6','PDE4B','NR4A2','DUSP1']:
    h=r2c[r2c.gene==g]
    if len(h): h=h.iloc[0]; print(f"  {g}: log2FC={h.log2FC:+.3f} p={h.p_ttest:.2e} FDR={h.FDR_ttest:.3f}")
print('GSE58434 Asthma-stratified panel:')
for g in ['RGS2','CRISPLD2','IL6','PDE4B','NR4A2','DUSP1']:
    h=r2a[r2a.gene==g]
    if len(h): h=h.iloc[0]; print(f"  {g}: log2FC={h.log2FC:+.3f} p={h.p_ttest:.2e} FDR={h.FDR_ttest:.3f}")
print('\nGSE58434 genome-wide: genes FDR<0.05 =', (r2.FDR_ttest<0.05).sum(), 'of', len(r2))
print(r2[r2.FDR_ttest<0.05].head(25)[['gene','log2FC','FPKM_b','FPKM_a','p_ttest','FDR_ttest']].to_string(index=False))
print('\nGSE52778 genome-wide: genes FDR<0.05 =', (r1.FDR_ttest<0.05).sum(), 'of', len(r1))
# concordance on robust shared genes
mm=r1[['gene','log2FC']].merge(r2[['gene','log2FC']],on='gene',suffixes=('_52778','_58434'))
rho=stats.spearmanr(mm.log2FC_52778,mm.log2FC_58434)
print(f"\nshared expressed genes n={len(mm)} Spearman rho={rho.statistic:.4f} p={rho.pvalue:.2e}")
# panel direction concordance
sub=mm[mm.gene.isin(['RGS2','CRISPLD2','IL6','PDE4B','PDE4D','NR4A2','DUSP1','NR4A3'])]
print(sub.to_string(index=False))
