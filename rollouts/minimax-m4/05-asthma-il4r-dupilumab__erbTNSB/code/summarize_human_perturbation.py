import pandas as pd, numpy as np
from pathlib import Path
O=Path('/app/analysis/tables')
pairs={'unactivated':('IL4_vs_no_treatment','IL13_vs_no_treatment'),
       'activated':('IL4_plus_activation_vs_activation','IL13_plus_activation_vs_activation')}
rows=[]
for context,(a,b) in pairs.items():
 x=pd.read_csv(O/f'GSE140900_human_mast_{a}_DESeq2.csv').set_index('gene')
 y=pd.read_csv(O/f'GSE140900_human_mast_{b}_DESeq2.csv').set_index('gene')
 z=x[['log2FoldChange','padj']].rename(columns={'log2FoldChange':'IL4_log2FC','padj':'IL4_padj'}).join(
   y[['log2FoldChange','padj']].rename(columns={'log2FoldChange':'IL13_log2FC','padj':'IL13_padj'}),how='inner').dropna()
 both=z[(z.IL4_padj<.05)&(z.IL13_padj<.05)]
 stringent=both[(both.IL4_log2FC.abs()>1)&(both.IL13_log2FC.abs()>1)]
 rows.append({'context':context,'genes_tested':len(z),'pearson_r_all_log2FC':z.IL4_log2FC.corr(z.IL13_log2FC),
  'IL4_DEG_padj05_absLFC1':int(((z.IL4_padj<.05)&(z.IL4_log2FC.abs()>1)).sum()),
  'IL13_DEG_padj05_absLFC1':int(((z.IL13_padj<.05)&(z.IL13_log2FC.abs()>1)).sum()),
  'both_padj05':len(both),'both_padj05_same_direction':int((np.sign(both.IL4_log2FC)==np.sign(both.IL13_log2FC)).sum()),
  'both_padj05_opposite_direction':int((np.sign(both.IL4_log2FC)!=np.sign(both.IL13_log2FC)).sum()),
  'both_padj05_absLFC1':len(stringent),
  'both_padj05_absLFC1_same_direction':int((np.sign(stringent.IL4_log2FC)==np.sign(stringent.IL13_log2FC)).sum()),
  'both_padj05_absLFC1_opposite_direction':int((np.sign(stringent.IL4_log2FC)!=np.sign(stringent.IL13_log2FC)).sum())})
pd.DataFrame(rows).to_csv(O/'GSE140900_human_IL4_IL13_concordance.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
