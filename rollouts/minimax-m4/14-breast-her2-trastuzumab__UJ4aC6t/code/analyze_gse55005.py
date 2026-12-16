import xlrd,gzip,glob,pandas as pd,numpy as np,os
base='/app/analysis/geo'
files={'BT474':'GSE55005_nexprs_bt474_bt474T.xls.gz','BTR50':'GSE55005_nexprs_btr50_btr50T.xls.gz','HCC1954':'GSE55005_nexprs_hcc1954_hcc1954T.xls.gz'}
rows=[]
for cell,fn in files.items():
 tmp=fn[:-3]; open(os.path.join(base,tmp),'wb').write(gzip.open(os.path.join(base,fn),'rb').read()); sh=xlrd.open_workbook(os.path.join(base,tmp)).sheet_by_index(0)
 dat=[[sh.cell_value(i,j) for j in range(sh.ncols)] for i in range(sh.nrows)]; d=pd.DataFrame(dat[1:],columns=dat[0]); d=d.rename(columns={d.columns[0]:'gene',d.columns[1]:'control',d.columns[2]:'trastuzumab'}); d['cell']=cell; rows.append(d[['gene','cell','control','trastuzumab']])
x=pd.concat(rows,ignore_index=True); x['control']=pd.to_numeric(x.control,errors='coerce'); x['trastuzumab']=pd.to_numeric(x.trastuzumab,errors='coerce'); x=x[x.gene.notna() & (x.gene!='')]
x['log2_control']=np.log2(x.control.clip(lower=0)+1); x['log2_trastuzumab']=np.log2(x.trastuzumab.clip(lower=0)+1); x['delta_log2']=x.log2_trastuzumab-x.log2_control
sel=['ERBB2','ERBB3','EGFR','PIK3CA','AKT1','MAPK1','PTEN','MKI67','PCNA','CCNB1','CCNE2','CDKN1A','CDKN1B','MYC','BCL2','BAX','CASP3','FAS','GZMB','SRC','GRB2','SHC1']
o=x[x.gene.isin(sel)].pivot_table(index='gene',columns='cell',values='delta_log2').reset_index(); print('genes',x.gene.nunique(),'samples',x.cell.nunique()*2); print(o.to_string(index=False)); o.to_csv(base+'/gse55005_selected_gene_effects.tsv',sep='\t',index=False)
# global effect summaries per cell
for cell,g in x.groupby('cell'):
 print('\n',cell,'n genes',len(g),'median delta',g.delta_log2.median(),'mean',g.delta_log2.mean(),'down frac',(g.delta_log2<0).mean(),'up frac',(g.delta_log2>0).mean())
 print('top down',g.nsmallest(8,'delta_log2')[['gene','delta_log2']].to_dict('records'))
 print('top up',g.nlargest(8,'delta_log2')[['gene','delta_log2']].to_dict('records'))
# pathway score: mean delta of proliferation genes and HER2 pathway genes
prolif=['MKI67','PCNA','CCNB1','CCNE2','MYC']; her2=['ERBB2','ERBB3','EGFR','PIK3CA','AKT1','MAPK1','GRB2','SHC1','SRC']
for cell,g in x.groupby('cell'):
 print(cell,'prolif_mean_delta',g[g.gene.isin(prolif)].delta_log2.mean(),'her2_mean_delta',g[g.gene.isin(her2)].delta_log2.mean())
x.to_csv(base+'/gse55005_gene_effects.tsv',sep='\t',index=False)
