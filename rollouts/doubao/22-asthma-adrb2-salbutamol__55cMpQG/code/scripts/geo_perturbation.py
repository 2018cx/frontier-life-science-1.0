import gzip, re
import numpy as np, pandas as pd
from scipy import stats

RAW='/app/data/raw/geo'; OUT='/app/analysis/tables'

def load(fp):
    with gzip.open(fp,'rt') as f:
        return pd.read_csv(f, sep=None, engine='python')

def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); q=np.empty(n); prev=1.0
    for rank in range(n,0,-1):
        i=o[rank-1]; prev=min(prev,p[i]*n/rank); q[i]=prev
    return np.minimum(q,1.0)

def paired_de_vec(pivot_fpkm, meta, treat_a, treat_b, min_fpkm=1.0):
    # pivot_fpkm: genes x samples; meta: smp -> donor,treat
    donors=sorted(meta.donor.unique())
    A=[]; B=[]; used=[]
    for dn in donors:
        sa=meta[(meta.donor==dn)&(meta.treat==treat_a)].smp.tolist()
        sb=meta[(meta.donor==dn)&(meta.treat==treat_b)].smp.tolist()
        if sa and sb:
            A.append(pivot_fpkm[sa].mean(axis=1).values)
            B.append(pivot_fpkm[sb].mean(axis=1).values)
            used.append(dn)
    A=np.log2(np.vstack(A).T+1.0); B=np.log2(np.vstack(B).T+1.0)  # genes x donors
    D=A-B; n=D.shape[1]
    meanD=D.mean(axis=1); sdD=D.std(axis=1, ddof=1)
    t=meanD/(sdD/np.sqrt(n)); p=2*stats.t.sf(np.abs(t), df=n-1)
    fpkma=np.power(2,A.mean(axis=1))-1; fpkb=np.power(2,B.mean(axis=1))-1
    res=pd.DataFrame({'gene':pivot_fpkm.index,'n_pairs':n,'log2FC':meanD,
        'fold_change_minus1':np.power(2,meanD)-1,
        f'meanFPKM_{treat_a}':fpkma, f'meanFPKM_{treat_b}':fpkb,'p':p})
    res=res[np.maximum(fpkma,fpkb)>=min_fpkm].copy()
    res['FDR']=bh(res.p.values)
    return res.sort_values('p').reset_index(drop=True)

# ---------- GSE52778 ----------
d1=load(f'{RAW}/GSE52778_FPKM.txt.gz').set_index('gene_short_name')
ll=[c for c in d1.columns if re.fullmatch(r'(Dex|Alb|Untreated|Alb_Dex)_LL\d+', c)]
meta1=[]
for c in ll:
    llid=int(c.split('LL')[1]); donor=(llid-1)//4+1
    treat=['Untreated','Dex','Alb','Alb_Dex'][(llid-1)%4]
    meta1.append((c,donor,treat))
meta1=pd.DataFrame(meta1, columns=['smp','donor','treat'])
piv1=d1[ll].apply(pd.to_numeric)
alb1=paired_de_vec(piv1, meta1,'Alb','Untreated')
dex1=paired_de_vec(piv1, meta1,'Dex','Untreated')
alb1.to_csv(f'{OUT}/GSE52778_albuterol_vs_untreated_DE.csv', index=False)
dex1.to_csv(f'{OUT}/GSE52778_dex_vs_untreated_DE.csv', index=False)

mean_fpkm1=d1[ll].apply(pd.to_numeric).mean(axis=1)
print('=== GSE52778 untreated HASM: adrenoceptor FPKM (genes with mean FPKM>1: %d of %d) ==='
      %((mean_fpkm1>1).sum(), len(mean_fpkm1)))
u_cols=meta1[meta1.treat=='Untreated'].smp
for g in ['ADRB1','ADRB2','ADRB3','ADRA1A','ADRA2A','ADRA2B']:
    if g in d1.index:
        r=int(mean_fpkm1.rank(ascending=False)[g])
        print(f'{g}: untreatedMeanFPKM={d1.loc[g,u_cols].astype(float).mean():.3f}  all-smp rank={r}/{len(d1)}')
print('\n=== GSE52778 albuterol vs untreated: top 15 ===')
print(alb1.head(15).to_string(index=False))
print('\n=== GSE52778 Dex vs untreated top 10 (comparator control) ===')
print(dex1.head(10)[['gene','log2FC','p','FDR']].to_string(index=False))
print('\n=== GSE52778 prespecified genes, albuterol arm ===')
for g in ['ADRB2','ADRB1','NR4A1','NR4A2','NR4A3','RGS2','DUSP1','CRISPLD2','PDE4D','FKBP5','TSC22D3']:
    hit=alb1[alb1.gene==g]
    if len(hit): print(g, hit[['log2FC','fold_change_minus1','p','FDR']].iloc[0].to_dict())

# ---------- GSE58434 ----------
d2=load(f'{RAW}/GSE58434_FPKM.txt.gz').set_index('gene_short_name')
with gzip.open(f'{RAW}/GSE58434_series_matrix.txt.gz','rt') as f:
    lines=[l.rstrip('\n') for l in f if l.startswith('!Sample_')]
acc=re.findall(r'"(S-\d+)"', next(l for l in lines if l.startswith('!Sample_title')))
chunks=[l for l in lines if l.startswith('!Sample_characteristics_ch1')]
diseases=re.findall(r'disease: ([^"]+)', chunks[0])
treatments=re.findall(r'treatment: ([^"]+)', chunks[1])
donors=re.findall(r'donor: ([^"]+)', chunks[2])
meta2=pd.DataFrame({'smp':acc,'disease':diseases,'treat':treatments,'donor':donors})
sample_cols=[c for c in d2.columns if c.startswith('S-') and c in set(meta2.smp)]
piv2=d2[sample_cols].apply(pd.to_numeric)
print('\n=== GSE58434 metadata counts ===')
print(meta2.groupby(['disease','treat']).size().to_string())
print('\n=== GSE58434 baseline HASM adrenoceptor FPKM ===')
for dis in ['Control','Asthma']:
    cols=meta2[(meta2.disease==dis)&(meta2.treat=='Baseline')].smp
    for g in ['ADRB1','ADRB2','ADRB3']:
        print(dis, g, round(float(d2.loc[g,cols].astype(float).mean()),3))
alb2=paired_de_vec(piv2, meta2,'Albuterol','Baseline')
alb2.to_csv(f'{OUT}/GSE58434_albuterol_vs_baseline_DE.csv', index=False)
print('\n=== GSE58434 albuterol vs baseline: top 15 ===')
print(alb2.head(15).to_string(index=False))
for dis in ['Control','Asthma']:
    r=paired_de_vec(piv2, meta2[meta2.disease==dis],'Albuterol','Baseline')
    r.to_csv(f'{OUT}/GSE58434_albuterol_vs_baseline_{dis}.csv', index=False)
    print(f'\n--- {dis} stratified top 8 (n pairs={r.n_pairs.iloc[0]}) ---')
    print(r.head(8)[['gene','log2FC','p','FDR']].to_string(index=False))

# ---------- concordance ----------
m=alb1[['gene','log2FC','p','FDR']].merge(alb2[['gene','log2FC','p','FDR']],on='gene',suffixes=('_52778','_58434'))
rho=stats.spearmanr(m.log2FC_52778,m.log2FC_58434); pear=stats.pearsonr(m.log2FC_52778,m.log2FC_58434)
shared=m[(m.FDR_52778<0.05)&(m.FDR_58434<0.05)].sort_values('log2FC_52778',ascending=False)
print(f'\n=== cross-dataset concordance n={len(m)} Spearman={rho.statistic:.3f} (p={rho.pvalue:.2e}) Pearson={pear.statistic:.3f} (p={pear.pvalue:.2e}) ===')
print('shared FDR<0.05:', len(shared))
print(shared.to_string(index=False))
m.to_csv(f'{OUT}/albuterol_signature_concordance.csv', index=False)
