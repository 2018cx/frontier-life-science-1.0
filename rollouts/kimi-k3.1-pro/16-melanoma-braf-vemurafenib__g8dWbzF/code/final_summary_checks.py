from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.stats import mannwhitneyu
A=Path('/app/analysis')
print('DEPENDENCY exact contrast primary:')
print(pd.read_csv(A/'dependency_contrasts.csv').to_string(index=False))
print('\nVALID GENE ATLAS BRAF:')
q=pd.read_csv(A/'dependency_whole_matrix_rechecked.csv');print(q[q.gene.eq('BRAF (673)')].to_string(index=False))
print('\nRAW count independent contrast:')
print(pd.read_csv(A/'raw_braf_contrasts.csv').to_string(index=False))
raw=pd.read_csv(A/'raw_braf_sequence_means.csv');mel=raw[raw.Melanoma]
pat=mel.groupby(['ModelID','PatientID','V600E'],as_index=False).BRAF_raw_log2FC.mean().groupby(['PatientID','V600E'],as_index=False).BRAF_raw_log2FC.mean()
a=pat[pat.V600E].BRAF_raw_log2FC;b=pat[~pat.V600E].BRAF_raw_log2FC
print('patient',len(a),len(b),'medians',a.median(),b.median(),'MW',mannwhitneyu(a,b,alternative='less').pvalue)
print('\nPRISM:')
print(pd.read_csv(A/'prism_vemurafenib_contrasts.csv').to_string(index=False))
pr=pd.read_csv(A/'prism_vemurafenib_profiles.csv');mr=pr[pr.OncotreePrimaryDisease.eq('Melanoma')]
print('PRISM mutant exceptions',mr[mr.V600E].nlargest(2,'LFC_cb')[['CellLineName','LFC_cb']].to_dict('records'))
print('PRISM non-call exceptions',mr[~mr.V600E].nsmallest(2,'LFC_cb')[['CellLineName','LFC_cb']].to_dict('records'))
print('\nTRANSCRIPTOMICS exact within lines:')
sig=pd.read_csv(A/'rnaseq_core_signature.csv');print(sig[sig.hour.eq(24)].to_string(index=False))
print('seven genes complete per line union=',set(pd.read_csv(A/'rnaseq_effects_final.csv').symbol))
print('No GLM auxiliary evidence used; only within-line count contrasts.')
print('\nSTRUCTURE raw record: 3OG7 A600 is missing from atom coordinates and residue 465, ligand atom count 33:')
lines=Path('/app/data/3og7.pdb').read_text().splitlines();lig=[x for x in lines if x.startswith('HETATM') and x[17:20]=='032']
print('ligand',len(lig),'missingA600',any(x.startswith('REMARK') and 'GLU A   600' in x for x in lines),'BRafGlu600',sum(x.startswith('ATOM') and x[17:20]=='GLU' and x[22:26].strip()=='600' for x in lines))
print('032 chemical matches raw query',json.load(open('/app/data/rcsb_032_entry_search.json')))
