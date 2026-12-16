import openpyxl,pandas as pd,numpy as np,re
from scipy import stats
from statsmodels.stats.multitest import multipletests
base='/app/analysis'
wb=openpyxl.load_workbook(base+'/geo/GSE284388_RSEM_expected_counts.xlsx',read_only=True); ws=wb.active
rows=list(ws.iter_rows(values_only=True)); h=list(rows[0]); d=pd.DataFrame(rows[1:],columns=h)
samples=[c for c in h if c.startswith('Con') or c.startswith('Her') or c.startswith('Bios')]
for c in samples: d[c]=pd.to_numeric(d[c],errors='coerce')
# library sizes and log2 CPM
lib=d[samples].sum(axis=0); cpm=d[samples].div(lib,axis=1)*1e6; log=np.log2(cpm+1)
meta=pd.DataFrame({'sample':samples,'group':[('control' if s.startswith('Con') else 'herceptin' if s.startswith('Her') else 'biosimilar') for s in samples]})
meta.to_csv(base+'/gse284388_sample_metadata.tsv',sep='\t',index=False)
# gene-level collapse by symbol (sum counts then CPM)
g=d[['SYMBOL']+samples].groupby('SYMBOL',as_index=False).sum(numeric_only=True); glib=g[samples].sum(axis=0); gcpm=g[samples].div(glib,axis=1)*1e6; glog=np.log2(gcpm+1); glog['SYMBOL']=g.SYMBOL
# differential tests
res=[]
for gene,row in glog.set_index('SYMBOL').iterrows():
 vals={k:row[list(meta[meta.group==k]['sample'])].to_numpy(dtype=float) for k in ['control','herceptin','biosimilar']}
 for comp in [('herceptin','control'),('biosimilar','control'),('herceptin','biosimilar')]:
  a,b=comp; x=vals[a]; y=vals[b]; t=stats.ttest_ind(x,y,equal_var=False)
  res.append({'gene':gene,'contrast':a+'_vs_'+b,'mean_a':x.mean(),'mean_b':y.mean(),'log2fc':x.mean()-y.mean(),'t':t.statistic,'p':t.pvalue,'n_a':len(x),'n_b':len(y)})
r=pd.DataFrame(res); r['fdr']=np.nan
for c,ix in r.groupby('contrast').groups.items():
    ok=r.loc[ix,'p'].notna() & np.isfinite(r.loc[ix,'p'])
    r.loc[ix[ok],'fdr']=multipletests(r.loc[ix[ok],'p'],method='fdr_bh')[1]
print('genes',glog.SYMBOL.nunique(),'samples',len(samples)); print('library sizes',lib.describe().to_string())
for c in r.contrast.unique():
 x=r[r.contrast==c]; print('\n',c,'FDR<.05',int((x.fdr<.05).sum()),'FDR<.1',int((x.fdr<.1).sum()),'p<.01',int((x.p<.01).sum()))
 print(x.sort_values('p').head(12).to_string(index=False))
sel=['ERBB2','ERBB3','EGFR','PIK3CA','AKT1','MAPK1','PTEN','MKI67','PCNA','CCNB1','CCNE2','CDKN1A','CDKN1B','MYC','BCL2','BAX','CASP3','FAS','GZMB','SRC','GRB2','SHC1']
print('\nselected'); print(r[r.gene.isin(sel)].sort_values(['contrast','p']).to_string(index=False))
r.to_csv(base+'/gse284388_de_tests.tsv',sep='\t',index=False)
# effect concordance Herceptin vs biosimilar
h=r[r.contrast=='herceptin_vs_control'].set_index('gene'); b=r[r.contrast=='biosimilar_vs_control'].set_index('gene'); o=h[['log2fc']].join(b[['log2fc']],lsuffix='_her',rsuffix='_bios').dropna();
print('\nconcordance all genes',stats.pearsonr(o.log2fc_her,o.log2fc_bios),stats.spearmanr(o.log2fc_her,o.log2fc_bios))
print('mean abs difference',np.abs(o.log2fc_her-o.log2fc_bios).mean(),'median',np.median(np.abs(o.log2fc_her-o.log2fc_bios)))
# pathway scores per sample
scores={}
for name,genes in {'proliferation':['MKI67','PCNA','CCNB1','CCNE2','MYC'],'her2_pathway':['ERBB2','ERBB3','EGFR','PIK3CA','AKT1','MAPK1','GRB2','SHC1','SRC'],'cell_cycle_inhibitors':['CDKN1A','CDKN1B']}.items():
 x=glog.set_index('SYMBOL').loc[[z for z in genes if z in glog.SYMBOL.values]].mean(axis=0)
 scores[name]=x
sc=pd.DataFrame(scores).reset_index().rename(columns={'index':'sample'}).merge(meta,on='sample'); print('\nscores'); print(sc.to_string(index=False))
for name in ['proliferation','her2_pathway','cell_cycle_inhibitors']:
 print('\n',name)
 for a,b in [('herceptin','control'),('biosimilar','control'),('herceptin','biosimilar')]:
  x=sc[sc.group==a][name]; y=sc[sc.group==b][name]; print(a,b,'delta',x.mean()-y.mean(),'p',stats.ttest_ind(x,y,equal_var=False).pvalue)
sc.to_csv(base+'/gse284388_scores.tsv',sep='\t',index=False)
