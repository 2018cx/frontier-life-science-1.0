import gzip,io,re,json,os
import numpy as np,pandas as pd,h5py
from scipy import stats
from scipy.sparse import csr_matrix
from statsmodels.stats.multitest import multipletests
OUT='/app/analysis/tables';LGF=open('/app/analysis/logs/more_analysis.log','w')
def log(*x):s=' '.join(str(z) for z in x);print(s);LGF.write(s+'\n');LGF.flush()
def bh(p):return multipletests(np.asarray(p,float),method='fdr_bh')[1]

def run53697():
 d=pd.read_csv('/app/data/raw/GSE53697_RNAseq_AD.txt.gz',sep='\t');raw=[c for c in d.columns if c.endswith('_raw')];L=np.log2(d[raw].values.astype(float)+1).T
 ad=np.array([c.startswith('A') for c in raw],float);X=np.column_stack([np.ones(len(ad)),ad]);B=np.linalg.lstsq(X,L,rcond=None)[0];res=L-X@B;se=np.sqrt((res**2).sum(0)/(len(ad)-2))*np.sqrt(np.linalg.inv(X.T@X)[1,1]);t=B[1]/se;p=2*stats.t.sf(abs(t),len(ad)-2)
 out=pd.DataFrame({'GeneID':d.GeneID,'symbol':d.GeneSymbol,'log2FC_AD_vs_CTRL':B[1],'t':t,'p':p}).sort_values('p');out.to_csv(OUT+'/GSE53697_AD_vs_CTRL.csv',index=False)
 j=np.where(d.GeneSymbol=='MAPT')[0][0];log('### GSE53697 DLPFC bulk RNAseq n',len(ad),'AD',int(ad.sum()),'CTRL',int((1-ad).sum()));log('MAPT row',out[out.symbol=='MAPT'].to_string(index=False));log('MAPT raw mean AD/CTRL',d[raw].values[j,ad==1].mean(),d[raw].values[j,ad==0].mean(),'n p<.05',sum(p<.05))

def run243292():
 p='/app/data/raw/GSE243292_Microglia_GEO.h5ad.gz'
 with gzip.open(p,'rb') as g:
  with h5py.File(g,'r') as f:
   sh=tuple(f['X'].attrs['shape']);X=csr_matrix((f['X/data'][:],f['X/indices'][:],f['X/indptr'][:]),shape=sh)
   def dec(n):
    c=f['obs/__categories/'+n][:];z=f['obs/'+n][:];return np.array([c[i] if i>=0 else None for i in z],dtype=object)
   samp=dec('sampleID');at=dec('atscore');genes=np.array([x.decode() if isinstance(x,bytes) else str(x) for x in f['var/genename'][:]])
 libs=np.asarray(X.sum(1)).ravel();Xc=X.multiply(10000/libs[:,None]).tocsr()
 rows=[];gs=[]
 for sm in sorted(set(samp)):
  m=samp==sm;v=np.asarray(Xc[m].mean(0)).ravel();rows.append(v);gs.append(at[m][0])
 rows=np.array(rows);gs=np.array(gs);gl=['MAPT','APP','NEFL','TUBB3','GSK3B','APOE'];gi=[list(genes).index(g) for g in gl]
 log('### GSE243292 human microglia snRNAseq');log('cells',X.shape[0],'genes',X.shape[1],'samples',len(rows),'pathology sample counts',pd.Series(gs).value_counts().to_dict())
 for g1,g2 in [(b'A-T-',b'A+T+'),(b'A+T-',b'A+T+')]:
  i1=np.where(gs==g1)[0];i2=np.where(gs==g2)[0];log('comparison',g1.decode(),len(i1),'vs',g2.decode(),len(i2))
  for j,g in enumerate(gl):
   t,pv=stats.ttest_ind(rows[i1,j],rows[i2,j],equal_var=False);log(g,'means',round(rows[i1,j].mean(),4),round(rows[i2,j].mean(),4),'p',pv)
 # save pseudobulk table
 df=pd.DataFrame(rows[:,gi],columns=gl);df['pathology']=gs;df.to_csv(OUT+'/GSE243292_microglia_pseudobulk_CP10K.csv',index=False)

def run254742_nb():
 x=pd.read_excel('/app/data/raw/GSE254742_raw_counts.xlsx').set_index('Entrez Gene ID');lib=x.sum(0).values
 dose=np.tile([0,10,25,50,75,100],2).astype(float);rep=np.repeat([0,1],6).astype(float)
 import statsmodels.api as sm
 rows=[]
 for gi,y in x.iterrows():
  if y.sum()==0:continue
  X=np.column_stack([np.ones(12),rep,dose])
  try:
   m=sm.GLM(y.values,X,family=sm.families.NegativeBinomial(alpha=.1),offset=np.log(lib)).fit()
   rows.append((gi,m.params[2],m.tvalues[2],m.pvalues[2]))
  except:rows.append((gi,np.nan,np.nan,np.nan))
 out=pd.DataFrame(rows,columns=['entrez','beta_dose_log','z','p']);out['fdr']=bh(out.p);out=out.sort_values('p');out.to_csv(OUT+'/GSE254742_NB_dose_response.csv',index=False)
 log('### GSE254742 NB GLM with library offset (dispersion alpha=0.1)')
 for g in [4137,5159,8654,2983,3767]:log('gene',g,out[out.entrez==g].to_string(index=False))
 log('n FDR<.05',int((out.fdr<.05).sum()),'of',len(out))

if __name__=='__main__':
 for fn in [run53697,run243292,run254742_nb]:
  try:fn()
  except Exception as e:log('ERROR',fn.__name__,repr(e))
