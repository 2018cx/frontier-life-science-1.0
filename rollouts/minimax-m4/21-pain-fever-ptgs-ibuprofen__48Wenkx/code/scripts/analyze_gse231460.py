import sys
sys.path.insert(0,'/app/analysis/scripts')
import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
f='/app/analysis/raw/geo/GSE231460_TPM_for_GEO_upload_COX2.txt.gz'
df=pd.read_csv(f,sep='\t')
expr=df.set_index('gene_name').drop(columns=['gene_id']).astype(float)
expr=expr[~expr.index.duplicated(keep='first')]
Y=np.log2(expr+1).T
Y.index=Y.index.str.replace(r'_ex\d+$','',regex=True)
groups=['siCont','siCont_TNF','siRobo4','siRobo4_TNF']
X=pd.get_dummies(pd.Categorical(Y.index,groups,ordered=True),dtype=float).reindex(columns=groups).to_numpy()
Yt=Y.to_numpy(); XtX_inv=np.linalg.inv(X.T@X); beta=XtX_inv@X.T@Yt; resid=Yt-X@beta; dof=X.shape[0]-X.shape[1]; s2=(resid**2).sum(axis=0)/dof
contrasts={'TNF_in_siControl':[-1,1,0,0],'ROBO4_knockdown_at_control':[-1,0,1,0],'TNF_in_siRobo4':[0,0,-1,1],'ROBO4_x_TNF':[1,-1,-1,1]}
res={}
for name,c in contrasts.items():
 c=np.array(c,float); est=beta.T@c; var=s2*(c@XtX_inv@c); t=np.divide(est,np.sqrt(var),out=np.zeros_like(est),where=var>0); p=2*stats.t.sf(np.abs(t),dof); p[var<=0]=1.0; fdr=multipletests(p,method='fdr_bh')[1]
 res[name]=pd.DataFrame({'log2FC':est,'t':t,'p':p,'FDR':fdr},index=Y.columns)
rows=[]
for gene in ['PTGS1','PTGS2']:
 for name,d in res.items():
  r=d.loc[gene]; rows.append({'gene':gene,'contrast':name,'log2FC':r.log2FC,'t':r.t,'p':r.p,'FDR':r.FDR})
out=pd.DataFrame(rows); out.to_csv('/app/analysis/out/gse231460_ptgs_contrasts.csv',index=False)
print(out.to_string(index=False,float_format=lambda x:f'{x:.5g}'))
summary=[]
for name,d in res.items(): summary.append({'contrast':name,'n_FDR05':int((d.FDR<.05).sum()),'n_FDR10':int((d.FDR<.10).sum()),'median_abs_log2FC':float(d.log2FC.abs().median())})
summary=pd.DataFrame(summary); summary.to_csv('/app/analysis/out/gse231460_global_summary.csv',index=False)
print('\nGLOBAL'); print(summary.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
Y[['PTGS1','PTGS2']].to_csv('/app/analysis/out/gse231460_ptgs_log2_tpm.csv')
