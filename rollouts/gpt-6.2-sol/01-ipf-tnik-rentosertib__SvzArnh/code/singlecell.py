import json,struct,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
D=Path('/app/data'); T=Path('/app/analysis/tables'); G='TNIK COL1A1 COL3A1 POSTN ACTA2 CTHRC1 FN1 DCN LUM PDGFRA EPCAM PTPRC PECAM1 GAPDH RPLP0'.split()
config=json.loads((D/'ucsc_dataset.json').read_text()); path=D/'ucsc_meta.tsv'; assert hashlib.md5(path.read_bytes()).hexdigest().startswith(config['fileVersions']['outMeta']['md5']); m=pd.read_table(path); assert len(m)==config['sampleCount'] and m.Cell.is_unique
for g in G:
 b=(D/f'ucsc_{g}.bin').read_bytes(); n=struct.unpack_from('<H',b)[0]; assert b[2:n+2].decode()==g; a=np.frombuffer(b,dtype='<u4',offset=n+2); assert len(a)==len(m); m[g]=a
print('source file metadata total',len(m),'SCT values present',m.nCount_SCT.notna().sum(), 'Cluster missing',m.Cluster.isna().sum()); m=m[m.Diagnosis.isin(['IPF','Control'])].copy();print('cell and donor counts',m.groupby('Diagnosis').agg(cells=('Cell','size'),donors=('Sample_Name','nunique')).to_dict());
for k in ['population','Cluster']:
 print('marker sanity check',k,m.groupby(k)[['EPCAM','PTPRC','PECAM1','DCN','ACTA2']].mean().round(2).to_string() if k=='population' else m[m.population=='Mesenchymal'].groupby(k)[['DCN','ACTA2','COL1A1','TNIK']].mean().round(2).to_dict());
# Favor counts per cell, because UCSC did not declare whether these integer counts are RNA or corrected SCT.
# Housekeeping ratio and library-depth scaled estimates are sensitivity checks.
m['detTNIK']=m.TNIK.gt(0); m['one']=1
idx=['Sample_Name','Diagnosis','Sample_Source','Cluster']; S=m.groupby(idx,observed=True)[G+['one','detTNIK','nCount_RNA','nCount_SCT']].sum().reset_index();
Ts=['Fibroblasts','HAS1 High Fibroblasts','Myofibroblasts','PLIN2+ Fibroblasts'];F=m[m.Cluster.isin(Ts)]; pooled=F.groupby(idx[:-1])[G+['one','detTNIK','nCount_RNA','nCount_SCT']].sum().reset_index().assign(Cluster='Fibroblast lineage'); S=pd.concat([S,pooled]); S['log100cell']=np.log2(100*(S.TNIK+0.5)/S.one); S['logHK']=np.log2(1000*(S.TNIK+0.5)/(S.RPLP0+S.GAPDH)); S['logRNA']=np.log2(1e6*(S.TNIK+0.5)/S.nCount_RNA); S['logSCT']=np.log2(1e6*(S.TNIK+0.5)/S.nCount_SCT.replace(0,np.nan)); S['detect']=S.detTNIK/S.one; S['fracMyofib']=S.set_index(['Sample_Name','Cluster']).one.div(pooled.set_index('Sample_Name').one,level='Sample_Name').to_numpy(); S.to_csv(T/'GSE135893_pseudobulk.tsv',index=False,sep='\t')
for minc in [10,20]:
 for label in ['Fibroblast lineage','Fibroblasts','Myofibroblasts','PLIN2+ Fibroblasts']:
  for src in [None,'Vanderbilt'] if minc==10 else [None]:
   q=S[(S.Cluster==label)&(S.one>=minc)]; q=q[q.Sample_Source==src] if src else q; a=q[q.Diagnosis=='IPF']; b=q[q.Diagnosis=='Control']; print('sc',minc,label,src,'IPF/control donors',len(a),len(b),'cells',a.one.sum(),b.one.sum(),end=' ');
   if min(len(a),len(b))<2: print(); continue
   for k in ['log100cell','logHK','logRNA','logSCT','detect']:
    x,y=a[k],b[k]; df=stats.ttest_ind(x,y,equal_var=False); diff=x.mean()-y.mean(); c=stats.t.interval(.95,df.df,loc=diff,scale=np.sqrt(x.var()/len(x)+y.var()/len(y))); print(k, np.round([diff,*c,df.pvalue],4).tolist(),end=' ')
   print()
q=pooled.set_index('Sample_Name'); myo=S[S.Cluster=='Myofibroblasts'].set_index('Sample_Name').one; f=(myo/q.one).fillna(0); print('Myofib fraction per donor median',f.groupby(q.Diagnosis).median().to_dict());
# Within donor comparison of activated myofibroblast vs reference fibroblast, using count-rate per cell and QC threshold.
for diag in ['IPF','Control']:
 q=S[(S.Diagnosis==diag)&(S.one>=10)&S.Cluster.isin(['Fibroblasts','Myofibroblasts'])].copy(); q['col1log']=np.log2(100*(q.COL1A1+0.5)/q.one); q['actal']=np.log2(100*(q.ACTA2+0.5)/q.one);
 for k in ['log100cell','logHK','col1log','actal']:
  w=q.pivot(index='Sample_Name',columns='Cluster',values=k).dropna(); d=w.Myofibroblasts-w.Fibroblasts; test=stats.ttest_1samp(d,0); print('myofib vs fibro within donor',diag,k,len(d),np.round([d.mean(),*test.confidence_interval(),test.pvalue],4).tolist())
