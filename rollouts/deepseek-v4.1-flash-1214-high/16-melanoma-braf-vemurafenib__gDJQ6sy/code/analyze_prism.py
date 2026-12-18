import pandas as pd, numpy as np, json
from scipy.stats import mannwhitneyu, ttest_ind, fisher_exact
model=pd.read_csv('/app/analysis/Model.csv',low_memory=False)
prism=pd.read_csv('/app/analysis/prism_cell_info.csv')
tr=pd.read_csv('/app/analysis/prism_treatment_info.csv')
col=tr.loc[tr.name.str.lower()=='vemurafenib','column_name'].tolist()
assert len(col)==1 and float(tr.loc[tr.name.str.lower()=='vemurafenib','dose'].iloc[0])==2.5
col=col[0]
mat=pd.read_csv('/app/analysis/prism_primary_rep_lfc.csv',index_col=0,usecols=['Unnamed: 0',col])
mat=mat.rename(columns={col:'vemurafenib_log2_LFC'})
mut=pd.DataFrame(json.load(open('/app/analysis/ccle_braf_mutations.json')))
mut_samples=set(mut.sampleId)
v600e=set(mut.loc[mut.proteinChange=='V600E','sampleId'])
frame=prism.merge(mat,left_on='row_name',right_index=True,how='left',validate='many_to_one').merge(model[['ModelID','CCLEName','OncotreeLineage','OncotreePrimaryDisease','OncotreeSubtype','CellLineName']],left_on='depmap_id',right_on='ModelID',how='left',validate='many_to_one')
frame['braf_status']=np.where(frame.CCLEName.isin(v600e),'BRAF V600E',np.where(frame.CCLEName.isin(mut_samples),'BRAF non-V600E',np.where(frame.ccle_name.isin(mut_samples)|frame.CCLEName.isin(mut_samples),'BRAF other','BRAF WT')))
# mutations were keyed to historical ccle_name; use exact match, and absence judged only against PRISM's listed cell lines found in CCLE sample table (conservatively sequenced set approximated by all cBio BRAF mutant only insufficient)
# Obtain CCLE sample IDs from samples endpoint separately; all current names absent from BRAF mutation calls can be WT if present in sequenced list saved below when available.
seq=set(json.load(open('/app/analysis/ccle_sequenced_samples.json'))) if __import__('os').path.exists('/app/analysis/ccle_sequenced_samples.json') else set()
frame['sequenced']=frame.ccle_name.isin(seq)
frame['braf_status']=np.where(frame.ccle_name.isin(v600e),'BRAF V600E',np.where(frame.ccle_name.isin(mut_samples),'BRAF non-V600E',np.where(frame.sequenced,'BRAF WT','unknown')))
mel=frame[(frame.OncotreePrimaryDisease=='Melanoma') & (frame.OncotreeLineage=='Skin') & frame.vemurafenib_log2_LFC.notna() & frame.braf_status.isin(['BRAF V600E','BRAF WT'])]
a=mel.loc[mel.braf_status=='BRAF V600E','vemurafenib_log2_LFC'].dropna().values
b=mel.loc[mel.braf_status=='BRAF WT','vemurafenib_log2_LFC'].dropna().values
u,p=mannwhitneyu(a,b,alternative='less')
t,pt=ttest_ind(a,b,equal_var=False,alternative='less')
def dstat(x):return {'n':len(x),'median':float(np.median(x)),'mean':float(np.mean(x)),'IQR':[float(np.quantile(x,.25)),float(np.quantile(x,.75))],'min':float(np.min(x)),'max':float(np.max(x)),'n_LFC_lt_-1':int((x<-1).sum())}
# all melanoma V600E by tissue subtype description
allv=frame[(frame.vemurafenib_log2_LFC.notna())&(frame.braf_status=='BRAF V600E')]
nonv=frame[(frame.vemurafenib_log2_LFC.notna())&(frame.braf_status=='BRAF V600E')&(frame.OncotreePrimaryDisease!='Melanoma')]
out={'drug_column':col,'dose_uM':2.5,'definition':'negative log2 LFC is lower viability than DMSO control','cutaneous_melanoma_V600E':dstat(a),'cutaneous_melanoma_BRAF_WT':dstat(b),'comparison':{'Mann_Whitney_U':float(u),'one_sided_p':float(p),'Welch_t':float(t),'one_sided_p':float(pt)},'V600E_all_tumors':dstat(allv.vemurafenib_log2_LFC.values) if len(allv) else None,'nonmelanoma_V600E_control':dstat(nonv.vemurafenib_log2_LFC.values) if len(nonv) else None,'annotated_rows':mel[['depmap_id','ccle_name','CellLineName','OncotreeSubtype','braf_status','vemurafenib_log2_LFC']].sort_values('vemurafenib_log2_LFC').to_dict('records')}
json.dump(out,open('/app/analysis/prism_results.json','w'),indent=2)
mel[['depmap_id','ccle_name','CellLineName','OncotreeSubtype','braf_status','vemurafenib_log2_LFC']].sort_values('vemurafenib_log2_LFC').to_csv('/app/analysis/prism_melanoma_annotated.csv',index=False)
print(json.dumps({k:v for k,v in out.items() if k!='annotated_rows'},indent=2))
