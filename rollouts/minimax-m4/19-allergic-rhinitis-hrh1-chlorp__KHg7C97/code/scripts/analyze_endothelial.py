#!/usr/bin/env python3
"""Own analysis of human endothelial histamine/HRH1 perturbation series.
GSE211726: 3 shNT + 3 shHRH1 primary ECs, all histamine treated.
GSE147333: 2 shNT + 2 shH1R HUVECs, all histamine treated.
GSE58663: 2 untreated + 2 histamine HUVECs (plus VEGF, not used here)."""
import numpy as np, pandas as pd
from scipy.stats import ttest_ind, spearmanr, pearsonr, binomtest
from statsmodels.stats.multitest import multipletests
RAW='/app/analysis/raw'; OUT='/app/analysis/out'; rng=np.random.default_rng(20261215)

def bh(p):
 p=np.asarray(p,float); out=np.full(p.shape,np.nan); ok=np.isfinite(p)
 if ok.any(): out[ok]=multipletests(p[ok],method='fdr_bh')[1]
 return out

def welch(logexpr,a,b):
 # a and b are sample-name lists; effect = mean(a)-mean(b)
 x=logexpr[a].to_numpy(); y=logexpr[b].to_numpy()
 eff=x.mean(1)-y.mean(1)
 p=ttest_ind(x,y,axis=1,equal_var=False,nan_policy='omit').pvalue
 return eff,p

# GSE211726
x=pd.read_csv(f'{RAW}/GSE211726_DEG_NT_vs_KD.txt.gz',sep='\t')
x=x.dropna(subset=['symbol']).drop_duplicates('symbol').set_index('symbol')
nt=['NT1','NT2','NT3']; kd=['KD1','KD2','KD3']
expr=x[nt+kd].astype(float)
keep=(expr[nt].mean(1)>=1)|(expr[kd].mean(1)>=1)
lx=np.log2(expr.loc[keep]+1)
eff,p=welch(lx,nt,kd)
res=pd.DataFrame({'mean_NT_RPKM':expr.loc[keep,nt].mean(1),'mean_KD_RPKM':expr.loc[keep,kd].mean(1),
                  'log2FC_NT_vs_KD_own':eff,'welch_p':p},index=lx.index)
res['welch_fdr']=bh(res.welch_p)
res['supplied_log2FC']=x.loc[res.index,'log2FC_NT_treat_vs_KD']
res['supplied_padj']=x.loc[res.index,'padj_NT_treat_vs_KD']
res=res.sort_values('welch_p')
res.to_csv(f'{OUT}/GSE211726_HRH1_knockdown_own_DE.tsv',sep='\t')
print('GSE211726 expressed genes tested',len(res),'FDR<0.05',int((res.welch_fdr<0.05).sum()),'FDR<0.05 & |log2FC|>=1',int(((res.welch_fdr<0.05)&(res.log2FC_NT_vs_KD_own.abs()>=1)).sum()))
print('GSE211726 HRH1 row')
print(res.loc[['HRH1']].to_string())
print('GSE211726 top 20 by own Welch p')
print(res.head(20).to_string())
common=res.dropna(subset=['supplied_log2FC'])
print('own vs supplied log2FC Pearson',pearsonr(common.log2FC_NT_vs_KD_own,common.supplied_log2FC))
print('own vs supplied log2FC Spearman',spearmanr(common.log2FC_NT_vs_KD_own,common.supplied_log2FC))

# GSE58663, collapse multiple RefSeq rows per symbol by sum
z=pd.read_csv(f'{RAW}/GSE58663_Gene_Expression_RPKM.txt.gz',sep='\t')
cols=['HUVEC_RNA-Seq_notx_rep1_RPKM','HUVEC_RNA-Seq_notx_rep2_RPKM','HUVEC_RNA-Seq_Histamine-7h_rep1_RPKM','HUVEC_RNA-Seq_Histamine-7h_rep2_RPKM']
z=z.dropna(subset=['Symbol']).groupby('Symbol')[cols].sum()
keep2=(z.mean(1)>=1)
lz=np.log2(z.loc[keep2]+1)
eff2,p2=welch(lz,cols[2:],cols[:2])
r2=pd.DataFrame({'mean_control_RPKM':z.loc[keep2,cols[:2]].mean(1),'mean_histamine_RPKM':z.loc[keep2,cols[2:]].mean(1),'log2FC_histamine_vs_control':eff2,'welch_p':p2},index=lz.index)
r2['welch_fdr']=bh(r2.welch_p); r2=r2.sort_values('welch_p'); r2.to_csv(f'{OUT}/GSE58663_histamine_vs_control_own_DE.tsv',sep='\t')
print('\nGSE58663 expressed genes tested',len(r2),'FDR<0.05',int((r2.welch_fdr<0.05).sum()))
print('GSE58663 HRH1 row'); print(r2.loc[['HRH1']].to_string())
print('GSE58663 top 20'); print(r2.head(20).to_string())

# GSE147333. Metadata maps CTRL1/2 to shNT and HA1/2 to shH1R; both histamine treated.
y=pd.read_excel(f'{RAW}/GSE147333_DEG_HA_vs_Ctrl.xlsx').rename(columns={'Name ':'symbol'}).dropna(subset=['symbol']).drop_duplicates('symbol').set_index('symbol')
ctrl=['ctrl_1','ctrl_2']; ha=['HA_1','HA_2']
expr3=y[ctrl+ha].astype(float); keep3=(expr3.mean(1)>=1); ly=np.log2(expr3.loc[keep3]+1)
eff3,p3=welch(ly,ctrl,ha)
r3=pd.DataFrame({'mean_shNT_RPKM':expr3.loc[keep3,ctrl].mean(1),'mean_shH1R_RPKM':expr3.loc[keep3,ha].mean(1),'log2FC_shNT_vs_shH1R_own':eff3,'welch_p':p3},index=ly.index)
r3['welch_fdr']=bh(r3.welch_p); r3=r3.sort_values('welch_p'); r3.to_csv(f'{OUT}/GSE147333_HRH1_knockdown_own_DE.tsv',sep='\t')
print('\nGSE147333 expressed genes tested',len(r3),'FDR<0.05',int((r3.welch_fdr<0.05).sum()))
print('GSE147333 HRH1 row'); print(r3.loc[['HRH1']].to_string())
print('GSE147333 top 20'); print(r3.head(20).to_string())

# Cross-series convergence: histamine response vs HRH1 dependency.
def permutation_spearman(a,b,n=10000):
 obs=spearmanr(a,b).statistic
 null=np.empty(n)
 for i in range(n): null[i]=spearmanr(a,rng.permutation(b)).statistic
 p=(1+np.sum(np.abs(null)>=abs(obs)))/(n+1)
 return obs,p
for name,other,col in [('GSE58663 histamine vs GSE211726 HRH1 dependency',r2,'log2FC_histamine_vs_control'),
                       ('GSE147333 HRH1 dependency vs GSE211726 HRH1 dependency',r3,'log2FC_shNT_vs_shH1R_own')]:
 m=res[[col if col in res else 'log2FC_NT_vs_KD_own']].join(other[[col]],lsuffix='_211726',rsuffix='_other',how='inner')
 a=m.iloc[:,0].to_numpy(); b=m.iloc[:,1].to_numpy()
 rho,pp=permutation_spearman(a,b)
 print('\nCONVERGENCE',name,'n_genes',len(m),'spearman_rho',rho,'permutation_p',pp,'pearson_r',pearsonr(a,b).statistic)
 m.to_csv(f'{OUT}/convergence_{name.split()[0]}_vs_GSE211726.tsv',sep='\t')

m=r2[['log2FC_histamine_vs_control']].join(res[['log2FC_NT_vs_KD_own','welch_fdr']],how='inner')
induced=m[m.log2FC_histamine_vs_control>=1]
print('\nHistamine-induced genes (log2FC>=1 in GSE58663): n',len(induced),'median HRH1-dependency log2FC in GSE211726',induced.log2FC_NT_vs_KD_own.median(),
      'fraction with positive HRH1 dependency',float((induced.log2FC_NT_vs_KD_own>0).mean()),'binomial p vs 0.5',binomtest(int((induced.log2FC_NT_vs_KD_own>0).sum()),len(induced),0.5).pvalue)
dep=res[(res.welch_fdr<0.05)&(res.log2FC_NT_vs_KD_own>=1)].join(r2[['log2FC_histamine_vs_control']],how='inner')
print('Strong HRH1-dependent induced genes in GSE211726 (FDR<0.05, log2FC>=1): n',len(dep),'median histamine log2FC in GSE58663',dep.log2FC_histamine_vs_control.median(),
      'fraction also histamine-induced (>=1)',float((dep.log2FC_histamine_vs_control>=1).mean()))
dep.sort_values('log2FC_NT_vs_KD_own',ascending=False).to_csv(f'{OUT}/GSE211726_strong_HRH1_dependent_with_histamine_response.tsv',sep='\t')
print(dep.sort_values('log2FC_NT_vs_KD_own',ascending=False).head(30).to_string())
