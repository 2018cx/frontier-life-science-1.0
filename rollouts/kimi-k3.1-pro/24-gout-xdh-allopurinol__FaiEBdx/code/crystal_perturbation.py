import pandas as pd,gzip,csv,json,numpy as np
path='/app/data/raw/GSE312908_RNA_Seq_TPM.txt.gz'
try:
 rows=[]
 with gzip.open(path,'rt') as f:
  r=csv.reader(f,delimiter='\t');h=next(r)
  for row in r:
   first=row[8].split('|')[0]
   if first in ['Cxcl2','Il1b','Xdh','Nlrp3']:rows.append(row)
except EOFError as e:
 print('TPM file incomplete; skipping replicate contrast, using complete DESeq2 tables',e)
 rows=[]
genes=['Il1b','Cxcl1','Cxcl2','Cxcl3','Ccl2','Ccl3','Ccl4','Il6','Nlrp3','Ptgs2','Tnf','Il10','Il1rn','Hmox1','Slc7a11','Xdh']
for hours in [2,5]:
 fn=f'/app/data/raw/GSE312908_C57_{hours}h_RNA.xlsx'
 d=pd.read_excel(fn)
 print('\nDESIGN',d.contrast.unique(),len(d),'FDR<.05',sum(d.padj<.05),'FDR<.05 and |LFC|>=1',sum((d.padj<.05)&(d.log2FoldChange.abs()>=1)))
 d[d.geneID.isin(genes)].to_csv('/app/analysis/tables/GSE312908_C57_response_genes_'+str(hours)+'h.tsv',sep='\t',index=False)
 print(hours,'response genes',d[d.geneID.isin(genes)][['geneID','baseMean','log2FoldChange','pvalue','padj']].to_string(index=False),flush=True)
