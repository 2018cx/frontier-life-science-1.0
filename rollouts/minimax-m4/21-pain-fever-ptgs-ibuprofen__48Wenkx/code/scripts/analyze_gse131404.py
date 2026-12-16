import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
f='/app/analysis/raw/geo/GSE131404_GEO_Cubillos_DC_IRE1_data.txt.gz'
d=pd.read_csv(f,sep='\t').set_index('Gene')
# median-of-ratios size factors on genes with positive counts in all samples.
pos=(d>0).all(axis=1); geo=np.exp(np.log(d.loc[pos]).mean(axis=1)); sf=d.loc[pos].div(geo,axis=0).median(axis=0); sf=sf/sf.expanding().mean().iloc[-1]
norm=d.div(sf,axis=1)
# parse groups
meta=pd.DataFrame({'sample':d.columns})
meta['genotype']=meta['sample'].str.split('.').str[0].map({'WT':'WT','KO':'IRE1_KO'})
meta['treatment']=meta['sample'].str.split('.').str[1].map({'unt':'untreated','Zym':'zymosan','LPS':'LPS'})
meta['group']=meta.genotype+'_'+meta.treatment
order=['WT_untreated','WT_zymosan','WT_LPS','IRE1_KO_untreated','IRE1_KO_zymosan','IRE1_KO_LPS']
meta=meta.set_index('sample'); print(meta.groupby('group').size().to_string())
# retain genes with mean normalized count >=1.
keep=norm.mean(axis=1)>=1; Y=np.log2(norm.loc[keep]+1).T
X=pd.get_dummies(pd.Categorical(meta.loc[Y.index,'group'],order,ordered=True),dtype=float).reindex(columns=order).to_numpy()
Yt=Y.to_numpy(); XtXi=np.linalg.inv(X.T@X); beta=XtXi@X.T@Yt; resid=Yt-X@beta; dof=X.shape[0]-X.shape[1]; s2=(resid**2).sum(axis=0)/dof
contrasts={'zymosan_in_WT':[-1,1,0,0,0,0],'LPS_in_WT':[-1,0,1,0,0,0],'IRE1_KO_at_untreated':[-1,0,0,1,0,0],'IRE1_KO_x_zymosan':[1,-1,0,-1,1,0],'IRE1_KO_x_LPS':[1,0,-1,-1,0,1]}
res={}
for name,c in contrasts.items():
 c=np.array(c,float); est=beta.T@c; var=s2*(c@XtXi@c); t=np.divide(est,np.sqrt(var),out=np.zeros_like(est),where=var>0); p=2*stats.t.sf(np.abs(t),dof); p[var<=0]=1; fdr=multipletests(p,method='fdr_bh')[1]
 res[name]=pd.DataFrame({'log2FC':est,'t':t,'p':p,'FDR':fdr},index=Y.columns)
targets={'Ptgs1':'ENSMUSG00000047250','Ptgs2':'ENSMUSG00000032487','Ptges':'ENSMUSG00000050737'}
rows=[]
for g,gid in targets.items():
 for name,r in res.items():
  x=r.loc[gid]; rows.append({'gene':g,'ensembl_id':gid,'contrast':name,'log2FC':x.log2FC,'t':x.t,'p':x.p,'FDR':x.FDR,'mean_norm_count':norm.loc[gid].mean()})
out=pd.DataFrame(rows); out.to_csv('/app/analysis/out/gse131404_ptgs_ptges_contrasts.csv',index=False)
print('\nTARGETS'); print(out.to_string(index=False,float_format=lambda x:f'{x:.5g}'))
summary=[]
for name,r in res.items(): summary.append({'contrast':name,'n_genes':len(r),'n_FDR05':int((r.FDR<.05).sum()),'n_FDR10':int((r.FDR<.10).sum())})
summary=pd.DataFrame(summary); summary.to_csv('/app/analysis/out/gse131404_global_summary.csv',index=False)
print('\nGLOBAL'); print(summary.to_string(index=False))
norm.loc[list(targets.values())].T.join(meta).to_csv('/app/analysis/out/gse131404_target_normalized_counts.csv')
