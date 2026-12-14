import pandas as pd, numpy as np, json, collections, warnings
warnings.filterwarnings('ignore')
D='/app/data/depmap'; I='/app/analysis/inputs'
eff24=pd.read_csv(f'{D}/CRISPRGeneEffect_24q4.csv', index_col=0)
eff21=pd.read_csv(f'{D}/Achilles_gene_effect_21q4.csv', index_col=0)

# clinical
cd=json.load(open('/tmp/clin2025.json'))
s=collections.defaultdict(dict)
for r in cd: s[r['sampleId']][r['clinicalAttributeId']]=r['value']
clin=pd.DataFrame(s).T.reset_index().rename(columns={'index':'sampleId'})
clin=clin.rename(columns={'DEPMAP_ID':'DepMapID'})
print('clinical cols sample:', [c for c in clin.columns if c in ('sampleId','DepMapID','ONCOTREE_LINEAGE','CANCER_TYPE','ONCOTREE_PRIMARY_DISEASE','ENGINEERED_MODEL','SAMPLE_CLASS')])

# mutations
trunc={'Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins','Splice_Site','Translation_Start_Site','Nonstop_Mutation'}
mut=pd.DataFrame(json.load(open(f'{I}/rb1_muts2025.json')))
if len(mut):
    mut['rb1_trunc']=mut['mutationType'].isin(trunc)
    mut['rb1_other']=mut['mutationType'].isin({'In_Frame_Del','In_Frame_Ins','Missense_Mutation'})
    ma=mut.groupby('sampleId')[['rb1_trunc','rb1_other']].max().reset_index()
else:
    ma=pd.DataFrame(columns=['sampleId','rb1_trunc','rb1_other'])
cna=pd.DataFrame(json.load(open(f'{I}/rb1_cna2025.json')))[['sampleId','value']].rename(columns={'value':'rb1_log2cna'})
ex=pd.DataFrame(json.load(open(f'{I}/expr2025.json'))).pivot(index='sampleId',columns='entrezGeneId',values='value')
ex=ex.rename(columns={2099:'ESR1',5241:'PGR',2625:'GATA3',3852:'KRT5',3861:'KRT14',5925:'RB1_TPM'})

df=clin.merge(ma,on='sampleId',how='left').merge(cna,on='sampleId',how='left').merge(ex.reset_index(),on='sampleId',how='left')
for c in ['rb1_trunc','rb1_other']: df[c]=df[c].fillna(False)
df['rb1_deepdel']=df['rb1_log2cna']<=-1.5
df['rb1_loss_strict']=df['rb1_trunc']|df['rb1_deepdel']
df['rb1_loss_inclusive']=df['rb1_loss_strict']|df['rb1_other']

# merge screens
pcol=lambda df,g: df.columns[df.columns.str.startswith(g+' ')][0]
df=df.set_index('DepMapID')
df['prmt5_chronos']=eff24[pcol(eff24,'PRMT5')].reindex(df.index)
df['prmt5_ceres']=eff21[pcol(eff21,'PRMT5')].reindex(df.index)
df=df.reset_index()
df.to_csv(f'{I}/pancancer_master.csv',index=False)

sc=df.dropna(subset=['prmt5_chronos'])
print('models with 24Q4 screen:', len(sc), '| breast:', (sc['ONCOTREE_LINEAGE']=='Breast').sum())
print('RB1 strict loss among screened:', sc['rb1_loss_strict'].sum(), '| inclusive:', sc['rb1_loss_inclusive'].sum())
br=sc[sc['ONCOTREE_LINEAGE']=='Breast'].copy()
br['ER_pos']=br['ESR1']>=8
print('\nbreast screened:', len(br), '| ER+:', br['ER_pos'].sum(), '| RB1 strict:', br['rb1_loss_strict'].sum())
print(pd.crosstab(br['ER_pos'], br['rb1_loss_strict']))
print('\nER+/RB1-loss lines:', br.loc[br.ER_pos & br.rb1_loss_strict, ['sampleId','ESR1','rb1_log2cna','rb1_trunc','prmt5_chronos']].to_string(index=False))
# agreement of 2019 vs 2025 RB1 calls on overlap
old=pd.read_csv(f'{I}/rb1_status_all.csv')
m=df[['sampleId','rb1_loss_strict']].merge(old[['sampleId','rb1_loss_strict']],on='sampleId',suffixes=('_25','_19'))
print('\nRB1 call agreement 2019 vs 2025:', (m.rb1_loss_strict_25==m.rb1_loss_strict_19).mean().round(3), 'n=',len(m))
