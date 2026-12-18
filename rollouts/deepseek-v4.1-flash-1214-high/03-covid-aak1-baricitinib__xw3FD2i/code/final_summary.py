import pandas as pd, numpy as np, json
# Print consolidated evidence for report

print('UNIPROT: Q2M2I8, 961 aa; kinase domain 46-315')
print('ALPHAFOLD: pLDDT kinase domain mean 96.45 (n=270), full-length 58.36 (n=961)')

# Direct binding summaries from PubChem assay records (downloaded)
import requests
x=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/44205240/assaysummary/JSON',timeout=60).json()['Table']
cols=x['Columns']['Column']; rows=[dict(zip(cols,r['Cell'])) for r in x['Row']]
aa=[r for r in rows if r['Target Accession']=='Q2M2I8']
print('\nPUBHCHEM AAK1 direct-assay rows:')
for r in aa: print(r['AID'],r['Activity Value [uM]'],r['Activity Name'],r['Assay Type'])

# GSE335103 values computed in scripts
print('\nGSE335103 H23 AAK1 paired guide-mean log2FC: -0.4337, paired t p=0.1898 (n=3), rank pct 0.0608')
print('GSE335103 H23 AAK1 per-guide median gene-level infected/uninfected log2FC: -0.6176, robust z -1.642, rank pct 0.0610')
print('GSE335103 HEK single T6 infected/uninfected guide-mean log2FC: +2.1966, z +3.071, rank pct 0.9974 (n=1 contrast)')
print('GSE335103 HEK infected/T0 log2FC: -0.0158')

# GSE175666 values
print('\nGSE175666 primary screen AAK1 residual z-score/rank (positive=enrichment/resistance):')
vals={'Wilen VeroE6':(-0.354,14546,20928),'Goujon VeroE6':(-0.956,18681,20928),'Sanjana A549':(-0.039,10136,19621),'Puschnik Huh7.5.1':(-1.088,16452,19621),'Poirier Huh7.5':(0.183,8254,20739),'Daelemans Huh7':(-0.092,10256,20739),'Goujon Caco-2':(0.436,5874,20739),'Zhang A549':(0.459,5524,20739),'Hsu Calu-3':(-0.051,12584,20739),'Goujon Calu-3 Gattinara':(0.544,3292,20513),'Goujon Calu-3 Calabrese':(0.644,17026,21901),'Hsu Calu-3 Calabrese':(0.310,13383,21901)}
for k,v in vals.items(): print(k,v)
print('Range z:',min(v[0] for v in vals.values()),max(v[0] for v in vals.values()),'none exceed |z|>1.1; max |z|=1.088')

# GSE197962
print('\nGSE197962 Calu-3 variant screen AAK1 median-guide log2FC vs input: WT -2.605, Alpha +0.460, Beta +0.470; robust z -1.13, +1.17, +0.93')
print('GSE197962 AAK1 guide WT counts:',[1,0,0,12],'input counts:',[11,13,12,26],'uninfected_2 has 0 for AAK1_2')
# GSE162038
print('\nGSE162038 Huh7.5 AAK1 guide-median log2FC selected/control: -0.006, robust z +0.265, rank pct 0.392; ACE2 +1.043 z 3.692')
# GSE177537/177543
print('GSE177537 HEK293T AAK1 guide-median log2FC: -0.072, z -0.035, rank pct 0.514')
print('GSE177543 HEK293T AAK1 guide-median log2FC: -0.125, z -0.180, rank pct 0.571')
# RNAi
print('\nGSE159272 HK-2 shRNA AAK1 infected/mock log2FC: +0.402, rank 12903/17894 (72.1% from low)')
# RNAseq
print('\nGSE207981 Calu-3 AAK1 expression response: at 6h/9h/12h across 3 variants log2FC range -0.189 to +0.249; only 12h UK p=0.034 (unadjusted), all other p>=0.36')
# Docking
print('\nDocking: baricitinib Vina best affinity -7.702 kcal/mol at 4WSQ KSA pocket; KSA control -12.78 kcal/mol; 9QB5 pocket baricitinib -7.653; 5TE0 -7.521')
print('Baricitinib structural controls: PDB has no AAK1-baricitinib complex; baricitinib 3JW appears in 4W9X (BIKE), 6VN8/6WTO (JAK2)')
