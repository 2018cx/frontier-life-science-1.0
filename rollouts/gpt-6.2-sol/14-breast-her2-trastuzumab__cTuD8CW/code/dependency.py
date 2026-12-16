from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy import stats
A=Path(__file__).parent

def load(k,idx=0):return pd.read_csv(A/f'dep_{k}.csv',index_col=idx)
def genes(d):return d.rename(columns=lambda x:x.split(' (')[0]);
def models():
 m=load('models','ModelID').query('OncotreeLineage == "Breast" and ModelType == "Cell Line" and DepmapModelType != "ZIMMBR"').copy(); print('Breast model types',m.DepmapModelType.value_counts().to_dict()); print('Origin',m.ModelDerivationMaterial.value_counts().to_dict());
 seg=load('segments',None); p=load('omicsprofiles','ProfileID'); loc=json.loads((A/'ensembl.download').read_text()); mid=(loc['start']+loc['end'])//2
 seg=seg[(seg.Chromosome.astype(str)=='17')&(seg.Start<=mid)&(seg.End>=mid)].join(p[['ModelID','Datatype']],on='ProfileID').dropna(subset=['ModelID']);print('segment matching',seg.Datatype.value_counts().to_dict());
 seg=seg[seg.ModelID.isin(m.index)].copy(); seg['wgs']=seg.Datatype.eq('wgs'); use=seg.sort_values(['wgs','ProfileID'],ascending=[False,True]).drop_duplicates('ModelID').set_index('ModelID').SegmentMean.rename('copyratio'); alt=seg.groupby('ModelID').SegmentMean.agg(['min','max']); print('conflicting calls 2.0',alt[(alt['min']<2)&(alt['max']>=2)].to_dict('index'))
 m=m.join(use); m['amp']=m.copyratio>=2; return m

def summary(d,g):
 y=d[[g,'copyratio','amp']].dropna(); a=y[y.amp][g]; b=y[~y.amp][g];
 if min(len(a),len(b))==0:return None
 u,p=stats.mannwhitneyu(a,b,alternative='two-sided'); return len(a),len(b),a.median(),b.median(),a.median()-b.median(),1-u/(len(a)*len(b)),p

def group(d,gl):
 return pd.DataFrame({g:summary(d,g) for g in gl if g in d}).T.set_axis(['n_amp','n_other','median_amp','median_other','difference','AUC_dep','MW_p'],axis=1)

if __name__=='__main__':
 m=models(); cols=['CellLineName','CCLEName','OncotreeSubtype','copyratio','amp']; print('copyratio',m.copyratio.describe().to_dict(),'amp model list',m[m.amp][cols].to_string());
 corr=genes(load('crispr_complete')); assert len(corr)>1000 and corr.index.is_unique, 'Incomplete corrected CRISPR matrix'; print('Corrected matrix size',len(corr));
 comp=['ERBB2','ERBB3','EGFR','ERBB4','GRB7','STARD3','PGAP3','MIEN1','CDK12','PSMD3','MED1','RPA3','POLR2D','HPRT1','ABCB1'];
 d=m.join(corr); print('Corrected'); print(group(d,comp).to_string());
 qc=d[d.ERBB2.notna() & d.copyratio.notna()].reset_index().sort_values('ModelID'); qc['patient']=qc.PatientID.fillna(qc.ModelID);
 print('CRISPR deduplicated patient',summary(qc.drop_duplicates('patient'),'ERBB2'))
 print('CRISPR measured and unmeasured copy ratio',d[d.ERBB2.notna()].copyratio.isna().value_counts().to_dict()); print('Corrected amplified examples',qc[qc.amp][cols+['ERBB2','ERBB3']].sort_values('ERBB2').to_string(index=False));
 rng=np.random.default_rng(2064); v=qc.loc[qc.amp,'ERBB2'].to_numpy(); w=qc.loc[~qc.amp,'ERBB2'].to_numpy(); boot=np.median(rng.choice(v,(20000,len(v))),axis=1)-np.median(rng.choice(w,(20000,len(w))),axis=1); print('Bootstrap median difference CI',np.quantile(boot,[.025,.975]));
 for thr in [1.75,2.25,2.5]: print('alternate ratio',thr,summary(d.assign(amp=d.copyratio>=thr),'ERBB2'))
 for k in ['drive','demeter_combined']:
  a=genes(load(k).T); print(k,'duplicate rows',a.index.duplicated().sum()); col=m.reset_index().dropna(subset=['CCLEName']).set_index('CCLEName').join(a); print(k,'RNAi'); print(group(col,comp).to_string());
  print(k,'ERBB2 measured and unmeasured copy ratio',col[col.ERBB2.notna()].copyratio.isna().value_counts().to_dict());
  q=col[col.ERBB2.notna() & col.copyratio.notna()].reset_index().sort_values('ModelID'); q['patient']=q.PatientID.fillna(q.ModelID); print(k,'deduplicated patient',summary(q.drop_duplicates('patient'),'ERBB2')); print(k,'ERBB2 amplified scores',q[q.amp][['CCLEName','copyratio','ERBB2']].sort_values('ERBB2').to_string(index=False));
 d[cols+list(corr.columns)].to_csv(A/'tables/depmap_breast.csv'); d[cols+['ERBB2','ERBB3']].to_csv(A/'tables/depmap_erbb2.csv')
