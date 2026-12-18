import pandas as pd,numpy as np,json
from scipy.stats import mannwhitneyu, spearmanr, pearsonr
m=pd.read_csv('/app/analysis/Model.csv',low_memory=False)
g=pd.read_csv('/app/analysis/depmap_selected_scores.csv',index_col=0)
mut=pd.DataFrame(json.load(open('/app/analysis/ccle_braf_mutations.json')))
seq=set(json.load(open('/app/analysis/ccle_sequenced_samples.json')))
vset=set(mut.loc[mut.proteinChange=='V600E','sampleId']); mset=set(mut.sampleId)
d=m.merge(g[['BRAF (673)','MAP2K1 (5604)','MAP2K2 (5605)','RAF1 (5894)']],left_on='ModelID',right_index=True,how='inner')
d['braf_status']=np.where(d.CCLEName.isin(vset),'BRAF V600E',np.where(d.CCLEName.isin(mset),'BRAF non-V600E',np.where(d.CCLEName.isin(seq),'BRAF WT','unknown')))
mel=d[(d.OncotreeLineage=='Skin')&(d.OncotreePrimaryDisease=='Melanoma')&(~d.OncotreeSubtype.fillna('').str.contains('Acral'))&d.braf_status.isin(['BRAF V600E','BRAF WT'])]
a=mel.loc[mel.braf_status=='BRAF V600E','BRAF (673)'].dropna(); b=mel.loc[mel.braf_status=='BRAF WT','BRAF (673)'].dropna()
u,p=mannwhitneyu(a,b,alternative='less')
def st(x):
 x=np.asarray(x); return {'n':len(x),'median':float(np.median(x)),'mean':float(np.mean(x)),'IQR':[float(np.quantile(x,.25)),float(np.quantile(x,.75))],'n_lt_-0.5':int((x<-.5).sum()),'n_lt_-1':int((x<-1).sum())}
# Control distributions in same V600E melanoma models
cols=pd.read_json('/app/analysis/depmap_selected_metadata.json')['columns'].to_dict()
common=[c for c,k in cols.items() if k=='common']; noness=[c for c,k in cols.items() if k=='nonessential']
sub=g.loc[mel.loc[mel.braf_status=='BRAF V600E','ModelID']]
common_med=sub[common].median(axis=1); noness_med=sub[noness].median(axis=1)
# relation to PRISM response
r=pd.read_csv('/app/analysis/prism_results.json') if False else None
pdat=pd.read_csv('/app/analysis/prism_melanoma_annotated.csv')
join=mel.merge(pdat[['depmap_id','vemurafenib_log2_LFC']],left_on='ModelID',right_on='depmap_id',how='inner')
jv=join[join.braf_status=='BRAF V600E'].dropna(subset=['vemurafenib_log2_LFC','BRAF (673)'])
rho,rhop=spearmanr(jv.vemurafenib_log2_LFC,jv['BRAF (673)'])
rpr,rpp=pearsonr(jv.vemurafenib_log2_LFC,jv['BRAF (673)'])
out={'definition':'DepMap Chronos gene effect: lower values denote stronger fitness loss after gene knockout','cutaneous_melanoma_BRAF_knockout_V600E':st(a),'cutaneous_melanoma_BRAF_knockout_BRAF_WT':st(b),'comparison':{'Mann_Whitney_U':float(u),'one_sided_p':float(p)},'within_V600E_control_distributions':{'common_essential_line_median':st(common_med),'nonessential_line_median':st(noness_med)},'same_model_PRISM_vs_BRAF_CRISPR_V600E':{'n':len(jv),'spearman_rho_negative_LFC_vs_lower_BRAF_score':float(rho),'spearman_p':float(rhop),'pearson_r':float(rpr),'pearson_p':float(rpp)},'models':mel[['ModelID','CellLineName','OncotreeSubtype','braf_status','BRAF (673)']].to_dict('records')}
json.dump(out,open('/app/analysis/depmap_results.json','w'),indent=2)
print(json.dumps({k:v for k,v in out.items() if k!='models'},indent=2))
