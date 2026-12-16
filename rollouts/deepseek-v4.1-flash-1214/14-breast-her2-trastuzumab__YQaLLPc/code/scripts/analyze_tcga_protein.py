import json,pandas as pd,numpy as np
from scipy.stats import spearmanr,mannwhitneyu
d=pd.read_csv('/app/analysis/derived/tcga_her2_patient_level.tsv',sep='\t',dtype={'id':str});p=json.load(open('/app/analysis/derived/tcga_protein.json'))
p2={k[:15]:v for k,v in p['HER2'].items()};ph={k[:15]:v for k,v in p['HER2_pY1248'].items()};d['protein']=d.id.map(p2);d['pY1248']=d.id.map(ph);q=d.dropna(subset=['protein','pY1248'])
print('N',len(q));print('spearman RNA vs protein',spearmanr(q.log2_tpm,q.protein));print('spearman CN vs protein',spearmanr(q.total_cn,q.protein));print('spearman RNA vs pY',spearmanr(q.log2_tpm,q.pY1248));print('spearman protein vs pY',spearmanr(q.protein,q.pY1248))
for label,mask in [('rna_high',q.rna_high),('CN>=10',q.total_cn>=10),('CN>=6',q.total_cn>=6)]:
 print(label,'n',sum(mask),'protein med high/low',q[mask].protein.median(),q[~mask].protein.median(),'MWU',mannwhitneyu(q[mask].protein,q[~mask].protein),'pY med',q[mask].pY1248.median(),q[~mask].pY1248.median())
q[['id','total_cn','log2_tpm','protein','pY1248']].to_csv('/app/analysis/derived/tcga_protein_aligned.tsv',sep='\t',index=False)
