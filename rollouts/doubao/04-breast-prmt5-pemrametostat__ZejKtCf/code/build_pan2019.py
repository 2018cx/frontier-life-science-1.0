import pandas as pd, numpy as np, json, collections, warnings
warnings.filterwarnings('ignore')
D='/app/data/depmap'; I='/app/analysis/inputs'
eff24=pd.read_csv(f'{D}/CRISPRGeneEffect_24q4.csv', index_col=0)
dep24=pd.read_csv(f'{D}/CRISPRGeneDependency_24q4.csv', index_col=0)
eff21=pd.read_csv(f'{D}/Achilles_gene_effect_21q4.csv', index_col=0)

# 2019 clinical (has lineage, DEPMAPID)
cd=json.load(open('/tmp/clindata.json'))
s=collections.defaultdict(dict)
for r in cd: s[r['sampleId']][r['clinicalAttributeId']]=r['value']
clin=pd.DataFrame(s).T.reset_index().rename(columns={'index':'sampleId'})
clin=clin.rename(columns={'DEPMAPID':'DepMapID'})
rb=pd.read_csv(f'{I}/rb1_status_all.csv')
# expression all-lineage query was breast-only earlier; fetch needed genes pan-cancer below
df=clin[['sampleId','DepMapID','LINEAGE','ONCOTREE_CODE','LINEAGE_MOLECULAR_SUBTYPE']].merge(
    rb[['sampleId','rb1_loss_strict','rb1_loss_inclusive','rb1_trunc','rb1_deepdel','rb1_other']],on='sampleId',how='left')
pcol=lambda d,g: d.columns[d.columns.str.startswith(g+' ')][0]
df=df.set_index('DepMapID')
df['prmt5_chronos']=eff24[pcol(eff24,'PRMT5')].reindex(df.index)
df['prmt5_dep24']=dep24[pcol(dep24,'PRMT5')].reindex(df.index)
df['prmt5_ceres']=eff21[pcol(eff21,'PRMT5')].reindex(df.index)
df=df.reset_index()
df.to_csv(f'{I}/pan2019_master.csv',index=False)
sc=df.dropna(subset=['prmt5_chronos'])
print('screened models merged:', len(sc))
print('lineages:', sc['LINEAGE'].value_counts().head(12).to_dict())
print('RB1 strict loss:', sc['rb1_loss_strict'].sum(), 'inclusive:', sc['rb1_loss_inclusive'].sum())
# breast subset with expression from 2019
br=pd.read_csv(f'{I}/breast_master.csv')
brm=sc[sc['LINEAGE']=='breast'].merge(br[['sampleId','ESR1','PGR','GATA3','KRT5','KRT14','subtype']],on='sampleId',how='left')
brm['ER_pos']=brm['ESR1']>=8
print('\nbreast screened:',len(brm),'with ESR1:',brm.ESR1.notna().sum(),'ER+:',brm.ER_pos.sum(),'RB1 strict:',brm.rb1_loss_strict.sum())
print(pd.crosstab(brm.ER_pos.fillna(False), brm.rb1_loss_strict))
brm.to_csv(f'{I}/breast_screened.csv',index=False)
print('\nRB1-loss breast lines with screens:')
print(brm.loc[brm.rb1_loss_strict,['sampleId','ESR1','ER_pos','prmt5_chronos','prmt5_dep24','prmt5_ceres']].to_string(index=False))
