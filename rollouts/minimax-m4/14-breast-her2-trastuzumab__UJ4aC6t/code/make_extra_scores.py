import pandas as pd,numpy as np
from scipy import stats
base='/app/analysis'
# GSE89216 cell-cycle score
g=pd.read_csv(base+'/gse89216_gene_values.tsv',sep='\t'); panel=['MKI67','PCNA','CCNB1','CCNE2','CDK1','TOP2A','BIRC5','MCM2','MCM6','E2F1']
x=g[g.gene.isin(panel)].groupby(['gsm','title','state','treatment'],as_index=False).VALUE.mean(); x=x.rename(columns={'VALUE':'cellcycle_score'}); x.to_csv(base+'/gse89216_cellcycle_score.tsv',sep='\t',index=False)
rows=[]
for state,z in x.groupby('state'):
 c=z[z.treatment=='control'].cellcycle_score; t=z[z.treatment=='trastuzumab'].cellcycle_score; rows.append({'state':state,'n_control':len(c),'n_trastuzumab':len(t),'control_mean':c.mean(),'trastuzumab_mean':t.mean(),'delta':t.mean()-c.mean(),'welch_p':stats.ttest_ind(t,c,equal_var=False).pvalue})
r=pd.DataFrame(rows); r.to_csv(base+'/gse89216_cellcycle_stats.tsv',sep='\t',index=False); print(r.to_string(index=False))
# GSE55005 score
x=pd.read_csv(base+'/geo/gse55005_gene_effects.tsv',sep='\t'); x=x[x.gene.isin(panel)].groupby('cell',as_index=False).delta_log2.mean().rename(columns={'delta_log2':'cellcycle_panel_mean_delta'}); x.to_csv(base+'/gse55005_cellcycle_score.tsv',sep='\t',index=False); print('\nGSE55005'); print(x.to_string(index=False))
# GSE284388 ERBB2 counts
import openpyxl
wb=openpyxl.load_workbook(base+'/geo/GSE284388_RSEM_expected_counts.xlsx',read_only=True); rows=list(wb.active.iter_rows(values_only=True)); h=list(rows[0]); d=pd.DataFrame(rows[1:],columns=h); samples=[c for c in h if c.startswith('Con') or c.startswith('Her') or c.startswith('Bios')]
for c in samples:d[c]=pd.to_numeric(d[c],errors='coerce')
out=[]
for gene in ['ERBB2','ERBB3','EGFR','MKI67','PCNA','CCNB1']:
 z=d[d.SYMBOL==gene][samples].iloc[0]; out.append({'gene':gene,'mean_expected_count':z.mean(),'min_expected_count':z.min(),'max_expected_count':z.max()})
pd.DataFrame(out).to_csv(base+'/gse284388_erbb2_counts.tsv',sep='\t',index=False); print('\nGSE284388 counts'); print(pd.DataFrame(out).to_string(index=False))
