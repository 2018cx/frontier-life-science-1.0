import sys
sys.path.insert(0,'/app/analysis/scripts')
from parse_geo_matrix import parse
import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
M,E=parse('/app/analysis/raw/geo/GSE34673_matrix_GSE34673_series_matrix.txt.gz')
print(M.to_string())
print(E.shape); print(E.loc[['10350516','10471721']].T.join(M).to_string())
M['genotype']=M['genotype/variation'].map({'WT':'WT','IL-6 KO':'IL6_KO'})
M['challenge']=M.treatment.str.contains('lipopolysaccharide').map({True:'LPS',False:'saline'})
M['group']=M.genotype+'_'+M.challenge
order=['WT_saline','WT_LPS','IL6_KO_saline','IL6_KO_LPS']
print('\nN',M.groupby('group').size().to_string())
Y=E.astype(float).T
X=pd.get_dummies(pd.Categorical(M.loc[Y.index,'group'],order,ordered=True),dtype=float).reindex(columns=order).to_numpy(); Yt=Y.to_numpy(); XtXi=np.linalg.inv(X.T@X); beta=XtXi@X.T@Yt; resid=Yt-X@beta; dof=X.shape[0]-X.shape[1]; s2=(resid**2).sum(axis=0)/dof
contrasts={'LPS_in_WT':[-1,1,0,0],'LPS_in_IL6_KO':[0,0,-1,1],'IL6_KO_at_saline':[-1,0,1,0],'IL6_KO_x_LPS':[1,-1,-1,1]}
res={}
for name,c in contrasts.items():
 c=np.array(c,float); est=beta.T@c; var=s2*(c@XtXi@c); t=np.divide(est,np.sqrt(var),out=np.zeros_like(est),where=var>0); p=2*stats.t.sf(np.abs(t),dof); p[var<=0]=1; fdr=multipletests(p,method='fdr_bh')[1]
 res[name]=pd.DataFrame({'effect':est,'t':t,'p':p,'FDR':fdr},index=Y.columns)
rows=[]
for g,probe in {'Ptgs1':'10471721','Ptgs2':'10350516'}.items():
 for name,r in res.items():
  x=r.loc[probe]; rows.append({'gene':g,'probe':probe,'contrast':name,**x.to_dict()})
out=pd.DataFrame(rows); out.to_csv('/app/analysis/out/gse34673_ptgs_contrasts.csv',index=False)
print('\nTARGET'); print(out.to_string(index=False,float_format=lambda x:f'{x:.5g}'))
summary=[]
for name,r in res.items(): summary.append({'contrast':name,'n_FDR05':int((r.FDR<.05).sum()),'n_FDR10':int((r.FDR<.10).sum())})
summary=pd.DataFrame(summary); summary.to_csv('/app/analysis/out/gse34673_global_summary.csv',index=False); print('\nGLOBAL'); print(summary.to_string(index=False))
