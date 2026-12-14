import pandas as pd, numpy as np, json, csv, collections, warnings
warnings.filterwarnings('ignore')
D='/app/data/depmap'; I='/app/analysis/inputs'

# ---- DepMap screens ----
eff24=pd.read_csv(f'{D}/CRISPRGeneEffect_24q4.csv', index_col=0)
dep24=pd.read_csv(f'{D}/CRISPRGeneDependency_24q4.csv', index_col=0)
eff21=pd.read_csv(f'{D}/Achilles_gene_effect_21q4.csv', index_col=0)
dep21=pd.read_csv(f'{D}/Achilles_gene_dependency_21q4.csv', index_col=0)
print('shapes', eff24.shape, eff21.shape)

# ---- QC pass models 24Q4 ----
qc=pd.read_csv(f'{D}/AchillesScreenQCReport_24q4.csv')
pass_models=set(qc.loc[qc['PassesQC']==True,'ModelID'])
print('QC pass models:', len(pass_models))

# ---- cBioPortal clinical ----
cd=json.load(open('/tmp/clindata.json'))
samps=collections.defaultdict(dict)
for r in cd: samps[r['sampleId']][r['clinicalAttributeId']]=r['value']
clin=pd.DataFrame(samps).T
clin.index.name='sampleId'; clin=clin.reset_index()
clin['DepMapID']=clin['DEPMAPID']

# ---- RB1 status (all lines) ----
mut=json.load(open(f'{I}/rb1_muts_all.json'))
trunc={'Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins','Splice_Site','Translation_Start_Site','Nonstop_Mutation'}
inframe={'In_Frame_Del','In_Frame_Ins','Missense_Mutation'}
m=pd.DataFrame(mut)
if len(m):
    m['rb1_trunc']=m['mutationType'].isin(trunc)
    m['rb1_other']=m['mutationType'].isin(inframe)
    mutagg=m.groupby('sampleId')[['rb1_trunc','rb1_other']].max().reset_index()
else:
    mutagg=pd.DataFrame(columns=['sampleId','rb1_trunc','rb1_other'])
cna=pd.DataFrame(json.load(open(f'{I}/rb1_cna_all.json')))
cna['rb1_deepdel']=cna['alteration']==-2
cnaagg=cna.groupby('sampleId')['rb1_deepdel'].max().reset_index()
rb=clin[['sampleId','DepMapID']].merge(mutagg,on='sampleId',how='left').merge(cnaagg,on='sampleId',how='left')
rb[['rb1_trunc','rb1_other','rb1_deepdel']]=rb[['rb1_trunc','rb1_other','rb1_deepdel']].fillna(False)
rb['rb1_loss_strict']=rb['rb1_trunc']|rb['rb1_deepdel']
rb['rb1_loss_inclusive']=rb['rb1_loss_strict']|rb['rb1_other']

# ---- expression for breast (from earlier query) ----
expr=json.load(open(f'{I}/expression.json'))
ex=pd.DataFrame(expr)[['sampleId','entrezGeneId','value']].pivot(index='sampleId',columns='entrezGeneId',values='value')
ex.columns=['ESR1','PGR','GATA3','KRT5','KRT14','RB1_expr'][[0,1,2,3,4,5]] if list(ex.columns)==[2099,5241,2625,3852,3861,5925] else ex.columns
ex=ex.rename(columns={2099:'ESR1',5241:'PGR',2625:'GATA3',3852:'KRT5',3861:'KRT14',5925:'RB1_expr'})

# breast clinical subset
br=pd.read_csv(f'{I}/breast_clinical.csv')
br=br.merge(rb[['sampleId','rb1_loss_strict','rb1_loss_inclusive','rb1_trunc','rb1_deepdel','rb1_other']],on='sampleId',how='left')
br=br.merge(ex.reset_index(),on='sampleId',how='left')
# ER+ labels
br['ER_pos_subtype']=br['subtype'].isin(['luminal','luminal_HER2_amp'])
# data-driven ESR1 threshold: kink via midpoint of bimodal distribution (use threshold 1.0? inspect first)
print('\nESR1 by subtype:')
print(br.groupby('subtype')['ESR1'].describe()[['count','mean','min','max']])
br.to_csv(f'{I}/breast_master.csv',index=False)
rb.to_csv(f'{I}/rb1_status_all.csv',index=False)
clin.to_csv(f'{I}/clinical_all.csv',index=False)
print('\nbreast n=',len(br),'RB1 strict:',br['rb1_loss_strict'].sum(),'inclusive:',br['rb1_loss_inclusive'].sum(),'ER+:',br['ER_pos_subtype'].sum())
print(pd.crosstab(br['ER_pos_subtype'], br['rb1_loss_strict']))
