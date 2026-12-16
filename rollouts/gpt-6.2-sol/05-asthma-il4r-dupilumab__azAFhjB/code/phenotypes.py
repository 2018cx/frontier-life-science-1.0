import pandas as pd,numpy as np,gzip,csv,re
from pathlib import Path
from scipy import stats
P=Path('/app/data/raw');T=Path('/app/analysis/tables');
def matrix(name):
 with gzip.open(P/name,'rt') as f:
  md={}
  for r in csv.reader(f,delimiter='\t'):
   if not r:continue
   if r[0]=='!series_matrix_table_begin': break
   if r[0].startswith('!Sample_'):md.setdefault(r[0][8:],[]).append(r[1:])
  d=pd.read_csv(f,sep='\t',index_col=0,comment='!').apply(pd.to_numeric,errors='coerce');d.index=d.index.astype(str)
 return d,md

def platform(p,genes):
 with (P/(p+'.tab.annot')).open() as f:
  for l in f:
   if l.startswith('ID\t'): cols=l.rstrip('\n').split('\t');break
  sel={}
  for row in csv.reader(f,delimiter='\t',quoting=csv.QUOTE_NONE):
   if len(row)!=len(cols):continue
   if 'Gene Symbol' in cols: symbols=row[cols.index('Gene Symbol')].split(' /// ')
   else: symbols=[a.split(' // ')[1] for a in row[cols.index('gene_assignment')].split(' /// ') if len(a.split(' // '))>1]; symbols=list(set(symbols))
   if len(symbols)==1 and symbols[0] in genes:sel[row[0]]=symbols[0]
 return sel

def summarize(d,c):
 m=d.mean(); ci=stats.t.interval(.95,len(d)-1,loc=m,scale=stats.sem(d));p=stats.ttest_1samp(d,0).pvalue
 print(c,'n',len(d),'effect',round(m,4),'CI',np.round(ci,4),'p',round(p,8),'contrasts',np.round(d,3));return m,p

def unpaired(d,c):
 a,b=d;res=stats.ttest_ind(a,b,equal_var=False);print(c,'n',len(a),len(b),'effect',round(a.mean()-b.mean(),4),'CI',np.round(res.confidence_interval(),4),'p',float(res.pvalue));return a.mean()-b.mean(),res.pvalue

if __name__=='__main__':
 genes=['POSTN','CLCA1','SERPINB2','IL4R','IL13RA1','STAT6','IFIT1','MX1']
 x,md=matrix('GSE19190.matrix.gz'); an=platform('GPL6244',genes);print('19190 probes',an);x=x.loc[x.index.intersection(an)];x=x.groupby(x.index.map(an)).median();titles=md['title'][0]
 for tr,ds,cil in [('IL4',[24,25,26],True),('IL13',[24,25,26],True),('IFNgamma',[21,24,25],False)]:
  d=[]
  for n in ds:
   ix=lambda tr:[i for i,s in enumerate(titles[:9] if cil else titles[:21]) if (cil or i>=9) and s.endswith(f'-D{n}-{tr}')][0]
   d.append((x.iloc[:,ix(tr)]-x.iloc[:,ix('C')]).rename(n))
  DD=pd.concat(d,axis=1); print('epithelial donor paired',tr)
  for g,row in DD.iterrows():summarize(row.to_numpy(),g)

 x,md=matrix('GSE4302.txt.gz'); an=platform('GPL570',genes);print('4302 probes',an);x=x.loc[x.index.intersection(an)]; gr=np.array(md['characteristics_ch1'][0]);keep=np.isin(gr,['sample type: Asthmatic at baseline','sample type: Healthy control','sample type: Smoker']); x=x.loc[:,keep];gr=gr[keep]; healthy=gr=='sample type: Healthy control'; asthma=gr=='sample type: Asthmatic at baseline'; smoking=gr=='sample type: Smoker'; x=x.sub(x.loc[:,healthy].median(axis=1),axis=0);x=x.groupby(x.index.map(an)).median();print('4302 case control')
 sig=x.loc[['POSTN','CLCA1','SERPINB2']].mean();
 for g,row in list(x.iterrows())+[('Type2 score',sig)]:
  for name,sel in [('asthma',asthma),('smokers',smoking)]:unpaired((row.to_numpy()[sel],row.to_numpy()[healthy]),(g,name))

 x,md=matrix('GSE26476.matrix.gz');an=platform('GPL1261',['Il4ra','Clca1','Serpinb2','Postn','Muc5ac','Ccl11','Ccl24','Gapdh','Actb','Clca3a1']);print('26476 probes',an);x=x.loc[x.index.intersection(an)];x=x.sub(x.iloc[:,2:4].mean(axis=1),axis=0);x=x.groupby(x.index.map(an)).median();x.columns=['rescue1','rescue2','KO1','KO2','WT1','WT2'];print('26476 log2 centered on KO pools');print(x.round(3).to_string());x.to_csv(T/'mouse_ko_rescue.tsv',sep='\t')
