import openpyxl,pandas as pd,numpy as np,os,warnings
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
base='/app/analysis'; wb=openpyxl.load_workbook(base+'/geo/GSE284388_RSEM_expected_counts.xlsx',read_only=True); rows=list(wb.active.iter_rows(values_only=True)); h=list(rows[0]); d=pd.DataFrame(rows[1:],columns=h)
samples=[c for c in h if c.startswith('Con') or c.startswith('Her') or c.startswith('Bios')]
for c in samples:d[c]=pd.to_numeric(d[c],errors='coerce')
g=d[['SYMBOL']+samples].groupby('SYMBOL',as_index=False).sum(numeric_only=True); g=g[g.SYMBOL.notna() & (g.SYMBOL!='')]
counts=g.set_index('SYMBOL')[samples].T.round().astype(int)
meta=pd.DataFrame({'sample':samples,'group':['control' if s.startswith('Con') else 'herceptin' if s.startswith('Her') else 'biosimilar' for s in samples]}).set_index('sample')
# remove genes with zero counts
counts=counts.loc[:,counts.sum(axis=0)>0]
print(counts.shape)
dds=DeseqDataSet(counts=counts,metadata=meta,design='~group',quiet=True,n_cpus=4)
dds.deseq2()
out=[]
for contrast in [['group','herceptin','control'],['group','biosimilar','control'],['group','herceptin','biosimilar']]:
 st=DeseqStats(dds,contrast=contrast,quiet=True,n_cpus=4); st.summary(); r=st.results_df.reset_index().rename(columns={'index':'gene','SYMBOL':'gene'}); r['contrast']=contrast[1]+'_vs_'+contrast[2]; out.append(r)
res=pd.concat(out,ignore_index=True); res.to_csv(base+'/gse284388_deseq2_results.tsv',sep='\t',index=False)
for c,x in res.groupby('contrast'):
 print(c,'n',len(x),'padj<.05',int((x.padj<.05).sum()),'padj<.1',int((x.padj<.1).sum()),'p<.01',int((x.pvalue<.01).sum()))
 print(x.sort_values('pvalue').head(8).to_string(index=False))
sel=['ERBB2','ERBB3','EGFR','PIK3CA','AKT1','MAPK1','PTEN','MKI67','PCNA','CCNB1','CCNE2','CDKN1A','CDKN1B','MYC','BCL2','BAX','CASP3','FAS','GZMB','SRC','GRB2','SHC1','CDK1','TOP2A','BIRC5','MCM2','MCM6','E2F1']
print('\nselected'); print(res[res['gene'].isin(sel)].sort_values(['contrast','pvalue']).to_string(index=False))
