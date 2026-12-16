import numpy as np,pandas as pd
from scipy import stats
D='/app/data/depmap/'
master=pd.read_pickle('/app/analysis/results/depmap_master.pkl')
b=master[master.is_cancer_breast & master.PRMT5_gene_effect.notna() & master.RB1_expr.notna() & master.ESR1_expr.notna()].copy()
ids=b.ModelID.tolist()
ge=pd.read_csv(D+'CRISPRGeneEffect.csv',index_col=0,low_memory=False).astype(np.float32)
Y=ge.loc[ids]
rb=(b.RB1_expr.to_numpy()-b.RB1_expr.mean())/b.RB1_expr.std(ddof=1)
er=(b.ESR1_expr.to_numpy()-b.ESR1_expr.mean())/b.ESR1_expr.std(ddof=1)
X=np.column_stack([np.ones(len(ids)),rb,er,rb*er])
names=Y.columns.to_numpy(); A=Y.to_numpy(dtype=float)
n,p=A.shape
B=np.empty((p,4)); SE=np.empty((p,4)); P=np.empty((p,4)); N=np.empty(p)
XtX_inv=np.linalg.inv(X.T@X)
for j in range(p):
 y=A[:,j]; ok=np.isfinite(y)
 if ok.sum()==n:
  beta=XtX_inv@X.T@y
  resid=y-X@beta
  dof=n-X.shape[1]
  s2=(resid@resid)/dof
  cov=s2*XtX_inv
 else:
  x=X[ok]; y=y[ok]; k=x.shape[0]
  if k<=X.shape[1]+1:
   B[j]=np.nan;SE[j]=np.nan;P[j]=np.nan;N[j]=k;continue
  inv=np.linalg.inv(x.T@x); beta=inv@x.T@y; resid=y-x@beta; dof=k-X.shape[1]
  s2=(resid@resid)/dof; cov=s2*inv
 B[j]=beta;SE[j]=np.sqrt(np.diag(cov));P[j]=2*stats.t.sf(np.abs(beta/SE[j]),dof);N[j]=ok.sum()
# BH
def bh(pv):
 out=np.full_like(pv,np.nan);ok=np.isfinite(pv);q=pv[ok];m=len(q);o=np.argsort(q);ranked=q[o]*m/np.arange(1,m+1);ranked=np.minimum.accumulate(ranked[::-1])[::-1];ranked=np.clip(ranked,0,1);tmp=np.empty(m);tmp[o]=ranked;out[ok]=tmp;return out
Q=np.column_stack([bh(P[:,i]) for i in range(4)])
out=pd.DataFrame({'gene':names,'n':N,'interaction_beta':B[:,3],'interaction_se':SE[:,3],'interaction_p':P[:,3],'interaction_fdr':Q[:,3],
                  'rb_beta':B[:,1],'rb_p':P[:,1],'rb_fdr':Q[:,1],'er_beta':B[:,2],'er_p':P[:,2],'er_fdr':Q[:,2]})
out.to_csv('/app/analysis/results/depmap_breast_genomewide_rb_esr1_interaction.csv',index=False)
idx=np.where(names=='PRMT5 (10419)')[0][0]
row=out.iloc[idx]
rank=(out.interaction_p<row.interaction_p).sum()+1
print('samples',n,'genes',p)
print('PRMT5',row.to_dict(),'rank',rank,'of',out.interaction_p.notna().sum())
print('genes FDR<.05 interaction',(out.interaction_fdr<.05).sum(),'PRMT5 FDR',row.interaction_fdr)
print('top10')
print(out.sort_values('interaction_p').head(10).to_string(index=False))
# ER+ only RB1 expression association
er_ids=b[b.ER_label.eq('ER+')].ModelID.tolist();Yer=ge.loc[er_ids].to_numpy(dtype=float);rbe=b[b.ER_label.eq('ER+')].RB1_expr.to_numpy();rbe=(rbe-rbe.mean())/rbe.std(ddof=1);Xe=np.column_stack([np.ones(len(er_ids)),rbe]);inv=np.linalg.inv(Xe.T@Xe);k=len(er_ids)
res=[]
for j in range(Yer.shape[1]):
 y=Yer[:,j];ok=np.isfinite(y)
 if ok.sum()<5:res.append((np.nan,np.nan));continue
 x=Xe[ok];yy=y[ok];ii=np.linalg.inv(x.T@x);be=ii@x.T@yy;e=yy-x@be;s2=(e@e)/(len(yy)-2);se=np.sqrt(s2*ii[1,1]);res.append((be[1],2*stats.t.sf(abs(be[1]/se),len(yy)-2)))
res=np.array(res);out2=pd.DataFrame({'gene':names,'rb_beta_ERpos':res[:,0],'p_ERpos':res[:,1]});out2['fdr_ERpos']=bh(out2.p_ERpos.to_numpy());out2.to_csv('/app/analysis/results/depmap_ERpos_genomewide_rb1expr.csv',index=False)
r=out2.iloc[idx];print('\nER+ only n',k,'PRMT5',r.to_dict(),'rank',(out2.p_ERpos<r.p_ERpos).sum()+1,'FDR<.05',(out2.fdr_ERpos<.05).sum())
