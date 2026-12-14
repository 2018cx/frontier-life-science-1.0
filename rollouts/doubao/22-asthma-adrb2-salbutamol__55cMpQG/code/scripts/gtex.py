import pandas as pd, numpy as np
f='/app/data/raw/gtex/GTEx_v8_gene_median_tpm.gct.gz'
g=pd.read_csv(f, sep='\t', skiprows=2)
g['symbol']=g['Name'].str.split('.').str[0]
# Description column holds symbol actually
idx=g.set_index('Description')
tissues=[c for c in g.columns if c not in ('Name','Description','symbol')]
for gene in ['ADRB2','ADRB1','ADRB3']:
    row=idx.loc[gene, tissues].astype(float).sort_values(ascending=False)
    print(f'\n== {gene}: top 12 of {len(tissues)} tissues (median TPM, GTEx v8) ==')
    for t,v in row.head(12).items(): print(f'{v:8.3f}  {t}')
lung=pd.DataFrame({gene: idx.loc[gene, tissues].astype(float) for gene in ['ADRB1','ADRB2','ADRB3']})
lung['ratio_B2_over_B1']=lung.ADRB2/lung.ADRB1.replace(0,np.nan)
print('\n== selected tissues ==')
sel=[t for t in tissues if any(k in t for k in ['Lung','Artery','Heart','Breast','Colon','Bladder','Uterus','Skin','Adipose - Sub'])]
print(lung.loc[sel].round(3).to_string())
# ranks in lung
lungcol='Lung'
ranks=(idx[tissues].astype(float).rank(ascending=False))
for gene in ['ADRB1','ADRB2','ADRB3']:
    print(f'Lung rank {gene}: {int(ranks.loc[gene,lungcol])} of {len(idx)} genes; TPM={idx.loc[gene,lungcol]:.3f}')
# fraction of tissues where B2>B1 and lung percentile
print('\nADRB2>ADRB1 in', int((lung.ADRB2>lung.ADRB1).sum()), 'of', len(lung), 'tissues')
lung.to_csv('/app/analysis/tables/gtex_adrenoceptors_by_tissue.csv')
