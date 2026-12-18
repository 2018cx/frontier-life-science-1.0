import pandas as pd,numpy as np,gzip
from scipy.stats import ttest_ind,ranksums,spearmanr,mannwhitneyu
from itertools import combinations
# Per-cell detection is compositional with library depth; use pseudobulk for abundance and exact state tests.
p=pd.read_csv('analysis/results/GSE135893_donor_pseudobulk.csv')
for gene in ['TNIK','CTHRC1','POSTN','COL1A1','COL3A1','MKI67']:
 df=p[(p['subset']=='special_fibroblasts')&(p.n_cells>=20)]
 print('IPF INTERNAL enrichment markers',gene,spearmanr(df[df.Diagnosis=='IPF']['TNIK_CP1e6'],df[df.Diagnosis=='IPF'][gene+'_CP1e6']))
print('MARKER_RESPONSES')
r=pd.read_csv('analysis/results/GSE135893_donor_statistics.csv')
print(r[r.gene=='TNIK'][['subset','IPF_n','control_n','difference','MW_p','det_IPF','det_control','det_MW_p']].to_string(index=False))
# A zero-count positive control in the largest high quality IPF donor demonstrates TNIK finding is not ubiquitous.
meta=pd.read_csv('analysis/data/UCSC_GSE135893_meta.tsv',sep='\t')
tnik=__import__('numpy').load('analysis/data/GSE135893_TNIK_raw_counts.npy')
ct=json.loads if False else None
meta['TNIK_raw']=tnik
for name,mask in [('myofibroblast',meta.celltype.eq('Myofibroblasts')),('HAS1high',meta.celltype.eq('HAS1 High Fibroblasts')),('othermesenchymal',meta.population.eq('Mesenchymal')&~meta.celltype.isin(['Myofibroblasts','HAS1 High Fibroblasts']))]:
 print(name,'cells by diagnosis/donors',pd.crosstab(meta.loc[mask,'Diagnosis'],meta.loc[mask,'Sample_Name']).to_string())
# One evidence determining state comparison among IPF: pairwise within-donor activated pool vs other stromal cells pseudobulk
wide=p[(p['subset'].isin(['activated_fibroblasts','special_fibroblasts','all_stromal']))&(p.n_cells>=20)&p.Diagnosis.isin(['IPF','Control'])].pivot_table(index=['donor','Diagnosis'],columns='subset',values=['TNIK_det','TNIK_CP1e6','n_cells'])
wide.columns=['_'.join(c) for c in wide.columns]
wide=wide.dropna(subset=['TNIK_det_activated_fibroblasts','TNIK_det_special_fibroblasts'])
wide['delta_detection']=wide.TNIK_det_activated_fibroblasts-wide.TNIK_det_special_fibroblasts
print('IPF only activated/fibroblasts double-nested',wide[wide.index.get_level_values('Diagnosis')=='IPF']['delta_detection'].to_string())
print('Count raw cells pairs',len(wide[wide.index.get_level_values('Diagnosis')=='IPF']))
# Declared missing marker in bulk would be recovered only if IPF has focal composition signal; all tissue mean gene score summarizes.
print('Donor-level complete raw counts all valid', (~np.isnan(p.select_dtypes('number'))).mean())
wide.to_csv('analysis/results/IPF_donor_state_detection.csv')
