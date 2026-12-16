#!/usr/bin/env python3
"""Paired fatal-asthma/control HASM analysis of GSE58434 FPKM data."""
import sys,json
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
path,meta_path,outprefix=sys.argv[1:4]
d=pd.read_csv(path,sep='\t')
meta=pd.DataFrame(json.load(open(meta_path)))
for key in ['disease','treatment','donor']:
    meta[key]=meta.characteristics.apply(lambda x: next((v.split(': ',1)[1] for v in x if v.startswith(key+': ')),None))
meta['matrix_column']=meta.title
missing=sorted(set(meta.matrix_column)-set(d.columns))
print('metadata samples absent from FPKM matrix:',missing)
meta=meta[meta.matrix_column.isin(d.columns)].copy()
expr=d[meta.matrix_column].copy(); expr.index=d.gene_short_name
expr=expr.groupby(level=0).sum()
log=np.log2(expr+0.1)
def cols(treatment,disease=None):
    q=meta[meta.treatment.eq(treatment)]
    if disease is not None:q=q[q.disease.eq(disease)]
    return q
def paired_matrix(treat,base='Baseline',disease=None):
    a=cols(treat,disease); b=cols(base,disease)
    m=a.merge(b,on='donor',suffixes=('_treat','_base'))
    xa=log[m.matrix_column_treat].to_numpy(); xb=log[m.matrix_column_base].to_numpy()
    return m,xa,xb
def tests(xa,xb):
    delta=xa-xb
    with np.errstate(all='ignore'):
        t,p=stats.ttest_1samp(delta,0,axis=1)
    return delta,t,p
# All paired albuterol response
m,xa,xb=paired_matrix('Albuterol')
delta,t,p=tests(xa,xb)
mean_fpkm=expr[meta.matrix_column].mean(axis=1).to_numpy()
res=pd.DataFrame({'gene':log.index,'mean_log2FC_albuterol_vs_baseline':delta.mean(axis=1),'t':t,'p':p,'mean_FPKM_all':mean_fpkm})
res['q_BH']=multipletests(res.p.fillna(1),method='fdr_bh')[1]
res=res.sort_values('p');res.to_csv(outprefix+'_albuterol_all_genes.csv',index=False)
print('donors paired albuterol',len(m),'asthma',int(m.disease_treat.eq('Asthma').sum()),'control',int(m.disease_treat.eq('Control').sum()))
for q in [0.05,0.01]:
 x=res[(res.mean_FPKM_all>=1)&(res.q_BH<q)]
 print('albuterol BH q<',q,'expressed genes',len(x),'up',int((x.mean_log2FC_albuterol_vs_baseline>0).sum()),'down',int((x.mean_log2FC_albuterol_vs_baseline<0).sum()))
print('\nTop 30 albuterol-response genes (mean FPKM>=1):')
print(res[res.mean_FPKM_all>=1].head(30).to_string(index=False))
# Disease-specific paired responses and interaction
out={}
for disease in ['Asthma','Control']:
 mm,a,b=paired_matrix('Albuterol',disease=disease); dd,tt,pp=tests(a,b)
 out[disease]=(mm,dd,tt,pp)
interaction=[]
for i,gene in enumerate(log.index):
 da=out['Asthma'][1][i]; dc=out['Control'][1][i]
 if np.allclose(da,0) and np.allclose(dc,0): interaction.append((gene,np.nan,np.nan,da.mean(),dc.mean()))
 else:
  interaction.append((gene,*stats.ttest_ind(da,dc,equal_var=False),da.mean(),dc.mean()))
inter=pd.DataFrame(interaction,columns=['gene','t_asthma_minus_control_delta','p','mean_delta_asthma','mean_delta_control'])
inter['mean_FPKM_all']=mean_fpkm
inter['mannwhitney_p']=[stats.mannwhitneyu(out['Asthma'][1][i],out['Control'][1][i],alternative='two-sided').pvalue
                         if np.ptp(np.r_[out['Asthma'][1][i],out['Control'][1][i]])>0 else 1
                         for i,gene in enumerate(log.index)]
inter['q_BH']=np.nan
expressed=inter.mean_FPKM_all>=1
inter.loc[expressed,'q_BH']=multipletests(inter.loc[expressed,'p'].fillna(1),method='fdr_bh')[1]
inter=inter.sort_values('p');inter.to_csv(outprefix+'_albuterol_disease_interaction.csv',index=False)
print('\nDisease-by-albuterol interaction FDR results:')
for q in [0.05,0.01]: print('q<',q,'among mean FPKM>=1',int((inter.q_BH<q).sum()))
print(inter[inter.mean_FPKM_all>=1].head(20).to_string(index=False))
# Baseline asthma-control comparison
base=cols('Baseline'); asthma=base[base.disease.eq('Asthma')]; control=base[base.disease.eq('Control')]
la=log[asthma.matrix_column].to_numpy();lc=log[control.matrix_column].to_numpy()
t_w,p_w=stats.ttest_ind(la,lc,axis=1,equal_var=False)
# Mann-Whitney per gene (slow but 23k manageable)
p_mw=np.array([stats.mannwhitneyu(la[i],lc[i],alternative='two-sided').pvalue
               if np.ptp(np.r_[la[i],lc[i]])>0 else 1 for i in range(len(log))])
base_res=pd.DataFrame({'gene':log.index,'mean_log2FPKMplus0.1_asthma':la.mean(axis=1),'mean_log2FPKMplus0.1_control':lc.mean(axis=1),'mean_log2FC_asthma_vs_control':la.mean(axis=1)-lc.mean(axis=1),'welch_t':t_w,'welch_p':p_w,'mannwhitney_p':p_mw})
base_res['welch_q_BH']=multipletests(base_res.welch_p.fillna(1),method='fdr_bh')[1]
base_res['mannwhitney_q_BH']=multipletests(base_res.mannwhitney_p.fillna(1),method='fdr_bh')[1]
base_res=base_res.sort_values('welch_p');base_res.to_csv(outprefix+'_baseline_asthma_vs_control.csv',index=False)
print('\nBaseline asthma vs control: n asthma',len(asthma),'n control',len(control))
base_res['mean_FPKM_all']=mean_fpkm
for q in [0.05,0.01]: print('Welch BH q<',q,'among mean FPKM>=1',int(((base_res.welch_q_BH<q)&(base_res.mean_FPKM_all>=1)).sum()))
print(base_res[base_res.mean_FPKM_all>=1].head(20).to_string(index=False))
# Selected genes with full paired values
sel=['ADRB2','ADRB1','ADRB3','GNAS','ADCY3','ADCY6','ADCY7','ADCY9','PRKACA','PDE4A','PDE4B','PDE4D','FOS','JUN','NR4A1','NR4A2','NR4A3','DUSP1','CREM','ATF3']
print('\nSelected genes:')
for gene in sel:
 if gene not in log.index: continue
 i=log.index.get_loc(gene)
 b_as=np.array([log.loc[gene,meta[(meta.donor==donor)&(meta.treatment=='Baseline')].matrix_column.iloc[0]] for donor in asthma.donor])
 b_co=np.array([log.loc[gene,meta[(meta.donor==donor)&(meta.treatment=='Baseline')].matrix_column.iloc[0]] for donor in control.donor])
 da=out['Asthma'][1][i];dc=out['Control'][1][i]
 print(gene,'baseline_mean_FPKM_asthma',float(expr.loc[gene,asthma.matrix_column].mean()),'control',float(expr.loc[gene,control.matrix_column].mean()),
       'baseline_log2FC_asthma_vs_control',float(b_as.mean()-b_co.mean()),'baseline_welch_p',float(stats.ttest_ind(b_as,b_co,equal_var=False).pvalue),
       'albuterol_delta_asthma',float(da.mean()),'p',float(stats.ttest_1samp(da,0).pvalue),'delta_control',float(dc.mean()),'p',float(stats.ttest_1samp(dc,0).pvalue),'interaction_p',float(inter.loc[inter.gene.eq(gene),'p'].iloc[0]))
print('\nADRB subtype FPKM all samples:')
print(expr.loc[[g for g in ['ADRB1','ADRB2','ADRB3'] if g in expr.index],meta.matrix_column].to_string())
# Albuterol versus vitamin-D response as an unrelated perturbation control.
mv,va,vb=paired_matrix('Vitamin-D')
dv,_,_=tests(va,vb)
keep=(expr[meta.matrix_column].mean(axis=1)>=1).to_numpy()
pe=stats.pearsonr(delta[keep].mean(axis=1),dv[keep].mean(axis=1));sp=stats.spearmanr(delta[keep].mean(axis=1),dv[keep].mean(axis=1))
print('\nAlbuterol vs vitamin-D mean log2FC correlation over expressed genes: Pearson',pe.statistic,'p',pe.pvalue,'Spearman',sp.statistic,'p',sp.pvalue,'n',int(keep.sum()),'paired vitamin-D donors',len(mv))
