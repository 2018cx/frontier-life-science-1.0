import json,pandas as pd
from pathlib import Path
OUT=Path('/app/analysis/tables')
j=json.load(open('/app/data/raw/GSE113185_ensembl_lookup.json'))
for n in ['IL4_IL13_vs_NS','IL6_vs_NS','IL6_sIL6R_vs_NS']:
 p=OUT/f'GSE113185_HBEC_{n}_DESeq2.csv';d=pd.read_csv(p)
 d.insert(1,'symbol',[j.get(x,{}).get('display_name') if j.get(x) else None for x in d.gene])
 d.to_csv(p,index=False)
 print(n)
 print(d.nsmallest(20,'pvalue')[['gene','symbol','baseMean','log2FoldChange','padj']].to_string(index=False))
