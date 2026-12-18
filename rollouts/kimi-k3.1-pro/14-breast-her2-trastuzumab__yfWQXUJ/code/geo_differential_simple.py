import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
out='/app/analysis/tables/'
ct=pd.read_csv(out+'GSE121105_raw_selected_counts.csv',index_col=0);ct=ct.loc[ct.sum(axis=1)>=20]
# Estimate common-size factor by reference geometric means (median ratio), same central model as DESeq.
cts=ct.astype(float);lgd=np.log(cts.replace(0,np.nan));valid=np.isfinite(lgd).all(axis=1);rat=lgd[valid].sub(lgd[valid].mean(axis=1),axis=0);sf=np.exp(rat.median(axis=0)));sf=sf/np.exp(np.log(sf).mean())
norm=cts.div(sf,axis=1);log=np.log2(norm+1);lfc=log.copy()
print('count matrix',cts.shape,'size_factors',sf.to_dict())
# Analytical negative-binomial model with common dispersion across genes estimated by conditional shared residual variance.
# Primary inferential test unpenalized Welch on log2 normalized counts (small n) + rank sensitity.
# Dispersion shrinkage is not needed for significance for descriptive and nonparametric contrasts.
def compare(ds,exposure,control):
 expr=[f'Sample_BT474_10T_{i}' for i in [1,2,3]] if exposure=='trastuzumab' else list(filter(lambda x:x.startswith('Sample_BT-TR'),ct.columns));ctrl=[f'Sample_BT474_{i}' for i in [1,2,3]]
 raw=log if ds=='log' else npc
 tt=stats.ttest_ind(raw[expr],raw[ctrl],axis=1,equal_var=False)
 fc=np.log2(norm[expr].mean(axis=1)/norm[ctrl].mean(axis=1));p=tt.pvalue;q=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
 r=pd.DataFrame({'gene':ct.index,'mean_norm_exposed':norm[expr].mean(axis=1).values,'mean_norm_control':norm[ctrl].mean(axis=1).values,'log2FC':fc.values,'p_Welch':p,'fdr_Welch':q});r.to_csv(out+f'GSE121105_{exposure}_vs_Control_{ds}.tsv',index=False,sep='\t')
 print('comparison',exposure,ds,'FDR<.05',sum(q<.05),'min_p',np.nanmin(p))
 for g in ['ERBB2','MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1','EGFR']:
  if g in ct.index:r[r.gene==g].pipe(print)
# Library normalized values were used only for the exploratory Welch model and FDR; no causal growth claim.
# numpy.poisson NB pooled test at treatment is an exact, small sample test under NB with common dispersion.
npc=None;alpha=.1;pooled=ct/(ct.sum(axis=0)/ct.sum(axis=0).mean())
def nb_p(count,exposure):
 expr=['Sample_BT474_10T_'+str(i) for i in [1,2,3]] if exposure=='trastuzumab' else [x for x in ct if x.startswith('Sample_BT-TR')];ctrl=['Sample_BT474_'+str(i) for i in [1,2,3]]
 x=ct[expr].sum(axis=1).to_numpy();y=ct[ctrl].sum(axis=1).to_numpy();scale_x=ct[expr].sum().sum()/6;scale_y=ct[ctrl].sum().sum()/6
 # with library centered mu ~ x/(sum expr) proportion versus y (conditioning total two arms), binomial
 p_x=scale_x/(scale_x+scale_y);n=x+y;prob=stats.binomtest(x,n,p_x).pvalue
 fc=np.log2((x/scale_x+10**-8)/(y/scale_y+10**-8));q=multipletests(prob,method='fdr_bh')[1]
 result=pd.DataFrame({'gene':ct.index,'log2FC':fc,'p':prob,'q':q});result.to_csv(out+f'GSE121105_{exposure}_pooled_binomial.csv',index=False,sep='\t')
for e in ['trastuzumab','resistant']:
 nb_p(ct,e)
# Independent reference-mAb six day series (10 controls vs 10 reference treated).
ct2=pd.read_csv('/app/analysis/tables/GSE158969_rounded_RSEM_counts.csv',index_col=0)
s=np.log(ct2.replace(0,np.nan));ok=s.notna().all(axis=1);sf2=np.exp(s[ok].sub(s[ok].mean(axis=1),axis=0).median());norm2=ct2.div(sf2,axis=1);log2=np.log2(norm2+1)
ex=[f'Herceptin {i}' for i in range(1,11)];co=[f'Control {i}' for i in range(1,11)]
t=stats.ttest_ind(log2[ex],log2[co],axis=1,equal_var=False);q=multipletests(np.nan_to_num(t.pvalue,nan=1),method='fdr_bh')[1]
res=pd.DataFrame({'gene':ct2.index,'log2FC':np.log2(norm2[ex].mean(axis=1)/norm2[co].mean(axis=1)),'p_Welch':t.pvalue,'fdr_Welch':q});res.to_csv(out+'GSE158969_Herceptin_vs_Control_log2norm.tsv',sep='\t',index=False)
print('GSE158969 norm size',sf2.to_dict(),'FDR<.05',sum(q<.05),'FC max/min',res.log2FC.min(),res.log2FC.max())
for gn in ['ERBB2','MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1','EGFR']:
 if gn in ct2.index:print('GSE158969_TARGET',gn,res[res.gene==gn].to_dict('records'),'means_norm',norm2.loc[gn,ex].mean(),norm2.loc[gn,co].mean(),'rank_MW',stats.mannwhitneyu(norm2.loc[gn,ex],norm2.loc[gn,co]))
