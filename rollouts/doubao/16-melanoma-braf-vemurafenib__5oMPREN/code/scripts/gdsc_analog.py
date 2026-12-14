import pandas as pd, numpy as np, scipy.stats as st
g=pd.read_csv('GDSC2_fitted_dose_response_24Jul22.csv')
plx=g[g.DRUG_NAME.str.contains('PLX-4720',na=False)].copy()
print('PLX-4720 GDSC2 rows:', len(plx), '| drug ids:', plx.DRUG_ID.unique())
si=pd.read_csv('sample_info.csv')[['DepMap_ID','stripped_cell_line_name','COSMICID','lineage','lineage_subtype']]
si['COSMICID']=pd.to_numeric(si.COSMICID,errors='coerce')
mut=pd.read_csv('mut_braf_nras_nf1.csv',dtype=str).drop_duplicates(subset=['DepMap_ID','Hugo_Symbol','Protein_Change'])
stt=mut.groupby('DepMap_ID').apply(lambda m: pd.Series({
 'BRAF_V600':m[(m.Hugo_Symbol=='BRAF')].Protein_Change.fillna('').str.contains('V600').any(),
 'BRAF_any':(m.Hugo_Symbol=='BRAF').any(),
 'NRAS_Q61':m[(m.Hugo_Symbol=='NRAS')].Protein_Change.fillna('').str.contains('Q61').any()}), include_groups=False).reset_index()
d=plx.merge(si,left_on='COSMIC_ID',right_on='COSMICID',how='inner').merge(stt,on='DepMap_ID',how='left')
d=d[(d.lineage=='skin')&(d.lineage_subtype=='melanoma')]
d['grp']=np.where(d.BRAF_V600==True,'BRAF_V600',np.where(d.NRAS_Q61==True,'NRAS_Q61',np.where(d.BRAF_any==True,'BRAF_other','BRAF_WT')))
print('melanoma lines matched:', d.DepMap_ID.nunique())
t=d.groupby('grp').LN_IC50.agg(['count','median',lambda x:x.quantile(.25),lambda x:x.quantile(.75)]).round(3)
t.columns=['n','median_LN_IC50','Q1','Q3']; print(t.to_string())
v=d[d.grp=='BRAF_V600'].LN_IC50; w=d[d.grp=='BRAF_WT'].LN_IC50; q=d[d.grp=='NRAS_Q61'].LN_IC50
def rbc(x,y):
    x=np.asarray(x);y=np.asarray(y)
    gt=((x[:,None]-y[None,:])>0).sum();lt=((x[:,None]-y[None,:])<0).sum()
    return (gt-lt)/(len(x)*len(y)),st.mannwhitneyu(x,y).pvalue
if len(v) and len(w):
    r,p=rbc(v,w); print('V600 vs WT LN_IC50: medians %.2f vs %.2f | p=%.2e rbc=%.3f'%(v.median(),w.median(),p,r))
if len(v) and len(q):
    r,p=rbc(v,q); print('V600 vs NRAS-Q61: medians %.2f vs %.2f | p=%.2e rbc=%.3f'%(v.median(),q.median(),p,r))
print('\n(note: lower LN_IC50 = more sensitive; PLX-4720 is a vemurafenib analog, not vemurafenib)')
d.to_csv('/app/analysis/results/gdsc_plx4720_melanoma.csv',index=False)
