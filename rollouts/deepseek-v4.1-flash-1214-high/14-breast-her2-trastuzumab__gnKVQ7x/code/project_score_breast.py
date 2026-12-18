import pandas as pd,numpy as np,json
from scipy import stats
# parse matrix preserving duplicates by model id, with source
D=pd.read_csv('/app/data/ProjectScore2_binary_matrix.tsv',sep='\t',header=None,dtype=str)
names=D.iloc[0,3:].tolist(); ids=D.iloc[1,3:].tolist(); sources=D.iloc[2,3:].tolist(); qc=D.iloc[3,3:].tolist(); genes=D.iloc[5:,1].tolist(); vals=D.iloc[5:,3:].apply(pd.to_numeric,errors='coerce').values
i=genes.index('ERBB2'); erbb2=vals[i]
M=pd.DataFrame({'model_id':ids,'model_name':names,'source':sources,'qc':qc,'erbb2':erbb2})
M['erbb2']=M.erbb2.astype(float)
print('columns',len(M),'unique model_id',M.model_id.nunique(),'unique names',M.model_name.nunique(),'dups',len(M)-M.model_id.nunique())
print('duplicate model ids with variable ERBB2 call',M.groupby('model_id').erbb2.nunique().value_counts().to_dict())
# dedup per model: any source calls dependent, mean, strict if all calls
md=M.groupby('model_id').agg(model_name=('model_name','first'),erbb2_any=('erbb2','max'),erbb2_all=('erbb2','min'),n_screen=('erbb2','size'),sources=('source',lambda x:','.join(x)))
ml=pd.read_csv('/app/data/model_list_latest.csv.gz'); ml=ml.drop_duplicates('model_id'); md=md.merge(ml[['model_id','tissue','cancer_type_detail','expression_data','cnv_data']],on='model_id',how='left')
print('matched model annotations',md.tissue.notna().sum(),'of',len(md))
print('\nERBB2 dependency calls overall:',md.erbb2_any.sum(),'/',md.erbb2_any.notna().sum(),md.erbb2_any.mean())
print('\nBy tissue:')
print(md.groupby('tissue').erbb2_any.agg(['count','sum','mean']).sort_values('mean',ascending=False).head(25).to_string())
# join CCLE 2019 breast sample info
j=json.load(open('/app/data/cbioportal_ccle_erbb2.json'))
def p(k): return pd.DataFrame(j[k]).set_index('sampleId').value
cl=pd.DataFrame(j['ccle_broad_2019_clinical']).pivot(index='sampleId',columns='clinicalAttributeId',values='value')
cc=pd.DataFrame({'cna':p('ccle_broad_2019_cna'),'mrna':p('ccle_broad_2019_rna_seq_mrna'),'prot':p('ccle_broad_2019_protein_quantification')}).reindex(cl.index)
cc['lineage']=cl.LINEAGE; cc['NAME']=cl.NAME; cc['CANCER_TYPE_DETAILED']=cl.CANCER_TYPE_DETAILED
cb=cc[cc.lineage=='breast'].copy();
# normalize names upper removing spaces/hyphens for match
def norm(s): return str(s).upper().replace(' ','').replace('-','').replace('_','')
cb['key']=cb.NAME.map(norm); md['key']=md.model_name.map(norm)
K=md.merge(cb,on='key',how='inner')
print('\nBreast CCLE matched ProjectScore models:',len(K)); print(K[['model_name','erbb2_any','n_screen','sources','cna','mrna','prot']].sort_values('mrna',ascending=False).to_string())
# Compare amplified CNA2 vs nonamplified
z=K.dropna(subset=['erbb2_any','cna']); tab=pd.crosstab(z.cna==2,z.erbb2_any); print('\nCNA2 vs ERBB2 dependency tab'); print(tab.to_string()); print('Fisher',stats.fisher_exact(tab))
# high mRNA among breast CNA/mRNA matched: top quartile or >200 RPKM
z2=K.dropna(subset=['erbb2_any','mrna']); print('\nmRNA high vs low')
for cut in [100,200,300,z2.mrna.median()]:
 tab=pd.crosstab(z2.mrna>cut,z2.erbb2_any); print('cut',cut,'n high',(z2.mrna>cut).sum()); print(tab.to_string()); print('Fisher',stats.fisher_exact(tab))
# strict dependent all screens
print('\nAny vs all dependent in CNA2 breast',K[K.cna==2][['model_name','erbb2_any','erbb2_all','sources']].to_string())
