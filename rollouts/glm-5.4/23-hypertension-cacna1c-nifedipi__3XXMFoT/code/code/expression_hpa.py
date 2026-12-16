"""CACNA1C expression: GTEx tissue (HPA-distributed rna_tissue_gtex.tsv) and single-cell type (HPA rna_single_cell_type.tsv)."""
import pandas as pd, numpy as np
OUT='/app/analysis/tables'
log=open('/app/analysis/logs/expression_summary.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); log.write(s+'\n')
gt=pd.read_csv('/app/data/derived/hpa/rna_tissue_gtex.tsv',sep='\t',usecols=['Gene name','Tissue','TPM','nTPM'])
sc=pd.read_csv('/app/data/derived/hpa/rna_single_cell_type.tsv',sep='\t')
P('single-cell columns:',list(sc.columns))
genes=['CACNA1C','CACNA1D','CACNA1S','CACNA1A','CACNA1B','CACNA1E','CACNA1G','CACNA1H','CACNB2','CACNA2D1','ACTA2','MYH11','TAGLN','PECAM1','VWF','CDH5','KCNMB1','KCNMA1','ATP2B1','NPPA']
t=gt[gt['Gene name'].isin(genes)].pivot_table(index='Tissue',columns='Gene name',values='nTPM')
ntissue=gt['Tissue'].nunique()
P(f'GTEx tissues in file: {ntissue}; genes: {len(gt["Gene name"].unique())}')
# rank of each tissue for CACNA1C among all genes' expression ranks within tissue
gr=gt.groupby('Tissue')['nTPM'].rank(ascending=False,method='min')
gt['rank_in_tissue']=gr; gt['n_genes_tissue']=gt.groupby('Tissue')['Gene name'].transform('count')
art=[]  # this HPA GTEx release (37 tissues) contains no artery samples
P('tissues with artery/aorta in name:',[x for x in t.index if 'artery' in x or 'aorta' in x])
c=gt[gt['Gene name']=='CACNA1C'].set_index('Tissue').loc[['heart muscle','skeletal muscle','kidney','liver','lung','cerebral cortex','urinary bladder','esophagus','colon']]
P(c[['nTPM','rank_in_tissue','n_genes_tissue']].to_string())
# tissue percentile of CACNA1C across tissues
allt=gt[gt['Gene name']=='CACNA1C'].set_index('Tissue')['nTPM'].sort_values(ascending=False)
P('\nCACNA1C nTPM across GTEx tissues (top 15):'); P(allt.head(15).to_string())
P('\nCACNA1C nTPM bottom 8:'); P(allt.tail(8).to_string())

tab=t.loc[['heart muscle','skeletal muscle','lung','kidney','liver','cerebral cortex','urinary bladder','esophagus','colon','stomach','testis','cerebellum'],genes[:12]].round(1)
tab.to_csv(f'{OUT}/gtex_cav_family_selected_tissues.csv')
P('\nCav family nTPM (GTEx via HPA), selected tissues (no artery tissue in this release):'); P(tab.to_string())
# ratio CACNA1D / CACNA1C across all tissues
r=(t['CACNA1D']/t['CACNA1C']).sort_values()
P('\nCACNA1D/CACNA1C nTPM ratio, lowest 10 tissues:'); P(r.head(10).round(3).to_string())
P('CACNA1D/CACNA1C ratio median over all tissues: %.3f'%r.median())
# VSMC marker correlation across tissues: Spearman of CACNA1C with ACTA2/MYH11 and with endothelial markers
from scipy.stats import spearmanr
for m in ['ACTA2','MYH11','TAGLN','PECAM1','VWF','CDH5','MYH7','NPPA']:
    if m in t: rho,pv=spearmanr(t['CACNA1C'],t[m]); P(f'Spearman across {len(t)} tissues: CACNA1C vs {m}: rho={rho:.3f} p={pv:.2g}')
# single-cell
scol=[c for c in sc.columns if 'cell type' in c.lower()]
P('\nsingle-cell file cell types:',sc['Cell type'].nunique())
s=sc[sc['Gene name'].isin(genes)]
scpiv=s.pivot_table(index='Cell type',columns='Gene name',values='nTPM')
scpiv.to_csv(f'{OUT}/single_cell_type_cav_family.csv')
P('\nSingle-cell type nTPM (HPA aggregate of public scRNA-seq): top 15 cell types for CACNA1C')
P(scpiv['CACNA1C'].sort_values(ascending=False).head(15).round(1).to_string())
smc='Smooth muscle cells'
for g in ['CACNA1C','CACNA1D','CACNA1H','CACNA1G','CACNA1S','CACNA1A','ACTA2','MYH11']:
    v=scpiv[g].sort_values(ascending=False)
    P(f'single-cell type rank of {g} in Smooth muscle cells: {list(v.index).index(smc)+1}/{len(v)} (nTPM={v[smc]:.1f}; median over cell types={v.median():.1f})')
P('\nselected cell types:'); P(scpiv.loc[[smc,'Cardiomyocytes','Endothelial cells','Fibroblasts','Skeletal myocytes','Excitatory neurons'],['CACNA1C','CACNA1D','CACNA1H','CACNA1G','CACNA1S','CACNA1A','ACTA2','MYH11','PECAM1']].round(1).to_string())
ratio=(scpiv['CACNA1D']/scpiv['CACNA1C']).sort_values()
P('\nCACNA1D/CACNA1C nTPM ratio by cell type, lowest 8:'); P(ratio.head(8).round(3).to_string()); P(f'SMC ratio={scpiv.loc[smc,"CACNA1D"]/scpiv.loc[smc,"CACNA1C"]:.3f}')
