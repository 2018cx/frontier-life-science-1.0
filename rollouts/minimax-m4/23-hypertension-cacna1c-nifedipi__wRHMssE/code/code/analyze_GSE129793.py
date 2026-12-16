#!/usr/bin/env python3
"""Paired donor analysis of GSE129793 iPSC-cardiomyocyte CCB RNA-seq."""
import pandas as pd, numpy as np, glob, os, re, json
from scipy import stats
root='/app/analysis/data/GSE129793_RAW/'
meta={
'GSM3722156':('113','Amlodipine'),'GSM3722157':('113','Diltiazem'),'GSM3722158':('113','Nifedipine'),'GSM3722159':('113','Vehicle'),'GSM3722160':('113','Verapamil'),
'GSM3722161':('116','Amlodipine'),'GSM3722162':('116','Diltiazem'),'GSM3722163':('116','Nifedipine'),'GSM3722164':('116','Vehicle'),'GSM3722165':('116','Verapamil'),
'GSM3722166':('273','Amlodipine'),'GSM3722167':('273','Diltiazem'),'GSM3722168':('273','Nifedipine'),'GSM3722169':('273','Vehicle'),'GSM3722170':('273','Verapamil')}
counts={}; tpms={}
for p in glob.glob(root+'*.genes.results.txt.gz'):
    gsm=os.path.basename(p).split('_')[0]
    d=pd.read_csv(p,sep='\t')
    d=d.set_index('gene_id')
    counts[gsm]=d['expected_count']; tpms[gsm]=d['TPM']
C=pd.DataFrame(counts); T=pd.DataFrame(tpms)
# DESeq2 median-of-ratios size factors on genes with positive geometric mean.
logc=np.log(C.replace(0,np.nan)); gm=logc.mean(axis=1); keep=gm.notna()
ratios=logc.loc[keep].sub(gm.loc[keep],axis=0)
sf=np.exp(ratios.median(axis=0)); sf=sf/sf.mean()
N=np.log2(C.div(sf,axis=1)+1)
samples=pd.DataFrame({'gsm':C.columns,'donor':[meta[g][0] for g in C.columns],'treatment':[meta[g][1] for g in C.columns]}).set_index('gsm')
print('samples',samples.to_string())
print('size factors',sf.round(4).to_dict())
print('library expected counts',C.sum().round().astype(int).to_dict())
# PCA on top 1000 variable genes
v=N.var(axis=1).sort_values(ascending=False).head(1000).index
X=N.loc[v].T; X=X-X.mean(); u,s,vt=np.linalg.svd(X,full_matrices=False); pcs=u*s
print('PCA variance explained',(s**2/(s**2).sum()).round(4)[:5].tolist())
for i,gsm in enumerate(X.index): print('PC',gsm,samples.loc[gsm,'donor'],samples.loc[gsm,'treatment'],round(pcs[i,0],3),round(pcs[i,1],3))
# paired tests each treatment vs vehicle
resall={}
for tr in ['Nifedipine','Amlodipine','Diltiazem','Verapamil']:
    rows=[]
    for gene in N.index:
        a=[]; b=[]
        for donor in ['113','116','273']:
            ga=samples[(samples.donor==donor)&(samples.treatment==tr)].index[0]
            gb=samples[(samples.donor==donor)&(samples.treatment=='Vehicle')].index[0]
            a.append(N.loc[gene,ga]); b.append(N.loc[gene,gb])
        a=np.array(a); b=np.array(b); diff=a-b
        if np.allclose(diff,0): p=1.0; t=0.0
        else: t,p=stats.ttest_rel(a,b)
        rows.append((gene,diff.mean(),t,p,np.mean(a),np.mean(b)))
    r=pd.DataFrame(rows,columns=['gene','log2FC','t','p','mean_treated','mean_vehicle']).set_index('gene')
    # BH
    order=np.argsort(r.p.values); q=np.empty(len(r)); q[order]=np.minimum.accumulate((r.p.values[order]*len(r)/np.arange(1,len(r)+1))[::-1])[::-1]; q=np.minimum(q,1); r['q']=q
    resall[tr]=r
    print('\n',tr,'vs Vehicle: FDR<0.05',int((r.q<0.05).sum()),'FDR<0.10',int((r.q<0.10).sum()),'nominal p<0.001',int((r.p<1e-3).sum()))
    print('top',r.sort_values('p').head(10)[['log2FC','p','q']].to_string())
    for gene in ['ENSG00000151067','ENSG00000148773','ENSG00000083857','ENSG00000133019','ENSG00000105618']:
        hit=r[r.index.str.startswith(gene)]
        if len(hit): print('target/control',hit[['log2FC','p','q']].to_string())
# correlation of genome-wide paired logFC profiles
fc=pd.DataFrame({tr:resall[tr].log2FC for tr in resall})
print('\nlogFC correlations')
print(fc.corr().round(3).to_string())
resall['Nifedipine'].to_csv('/app/analysis/results/GSE129793_nifedipine_vs_vehicle.tsv',sep='\t')
fc.to_csv('/app/analysis/results/GSE129793_logFC_profiles.tsv',sep='\t')
json.dump({'size_factors':sf.to_dict(),'pca_variance':(s**2/(s**2).sum()).tolist()},open('/app/analysis/results/GSE129793_qc.json','w'),indent=1)
