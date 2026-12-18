import pandas as pd,numpy as np,json
from scipy import stats
D=pd.read_csv('/app/data/ProjectScore2_binary_matrix.tsv',sep='\t',header=None,dtype=str)
names=D.iloc[0,3:].tolist(); ids=D.iloc[1,3:].tolist(); src=D.iloc[2,3:].tolist(); genes=D.iloc[5:,1].tolist(); vals=D.iloc[5:,3:].apply(pd.to_numeric,errors='coerce').values; e=vals[genes.index('ERBB2')]
M=pd.DataFrame({'model_id':ids,'model_name':names,'source':src,'call':e})
md=M.groupby('model_id').agg(model_name=('model_name','first'),erbb2_dep_any=('call','max'),erbb2_dep_all=('call','min'),n_screens=('call','size'),sources=('source',lambda x:','.join(sorted(set(x)))))
# Require no disagreement across sources for strict table, define consensus mean
md['erbb2_call_mean']=md.erbb2_dep_any # any
ml=pd.read_csv('/app/data/model_list_latest.csv.gz').drop_duplicates('model_id'); md=md.merge(ml[['model_id','tissue','cancer_type_detail']],on='model_id',how='left')
print('Project Score2 models with a call:',len(md),'ERBB2 calls:',md.erbb2_dep_any.sum(),'strict all-screen calls:',md.erbb2_dep_all.sum())
br=md[md.tissue=='Breast'].copy(); print('Breast models:',len(br),'any:',br.erbb2_dep_any.sum(),'all:',br.erbb2_dep_all.sum())
print('Top tissues by ERBB2 any:',md.groupby('tissue').erbb2_dep_any.agg(['sum','count','mean']).sort_values('mean',ascending=False).head(10).to_string())
# CCLE CNA/mRNA
j=json.load(open('/app/data/cbioportal_ccle_erbb2.json')); cl=pd.DataFrame(j['ccle_broad_2019_clinical']).pivot(index='sampleId',columns='clinicalAttributeId',values='value')
def p(k): return pd.DataFrame(j[k]).set_index('sampleId').value
cc=pd.DataFrame({'cna':p('ccle_broad_2019_cna'),'mrna':p('ccle_broad_2019_rna_seq_mrna'),'prot':p('ccle_broad_2019_protein_quantification')}).reindex(cl.index); cc['lineage']=cl.LINEAGE; cc['NAME']=cl.NAME; cc=cc[(cc.lineage=='breast')]
def norm(s): return str(s).upper().replace(' ','').replace('-','').replace('_','')
cc['key']=cc.NAME.map(norm); br['key']=br.model_name.map(norm); k=br.merge(cc,on='key')
print('\nMatched breast models:',len(k))
print(k[['model_name','cna','mrna','prot','erbb2_dep_any','erbb2_dep_all','n_screens','sources']].sort_values('mrna',ascending=False).to_string())
for lab,col,cond in [('CNA=2','cna',lambda z:z.cna==2),('mRNA>100','mrna',lambda z:z.mrna>100),('mRNA>200','mrna',lambda z:z.mrna>200)]:
 z=k.dropna(subset=[col,'erbb2_dep_any']); tab=pd.crosstab(cond(z),z.erbb2_dep_any); print('\n',lab,'n',len(z)); print(tab.to_string()); print('Fisher',stats.fisher_exact(tab))
 z2=k.dropna(subset=[col,'erbb2_dep_all']); tab2=pd.crosstab(cond(z2),z2.erbb2_dep_all); print('strict',tab2.to_string(),'Fisher',stats.fisher_exact(tab2))
# overall breast CNA2 dependency vs mRNA etc
