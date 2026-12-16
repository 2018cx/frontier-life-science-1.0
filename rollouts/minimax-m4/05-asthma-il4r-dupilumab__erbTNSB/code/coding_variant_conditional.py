import numpy as np,pandas as pd
from scipy.stats import norm
from pathlib import Path
O=Path('/app/analysis/tables');meta=pd.read_csv(O/'IL4R_1000G_EUR_matched_variants.tsv',sep='\t')
z=np.load('/app/data/raw/1000G/IL4R_EUR_dosages.npz',allow_pickle=True);G=z['dosages'].astype(float);G=np.where(np.isnan(G),np.nanmean(G,axis=1,keepdims=True),G);G-=G.mean(1,keepdims=True);G/=G.std(1,keepdims=True);n=G.shape[1]
meta['asthma_z']=meta.beta/meta.standard_error
meta['eQTL_z']=meta.eqtl_z
ids=['rs1110470','rs3785356','rs3024664','rs1805010','rs1801275','rs1981551','rs2239347']
idx={x:int(meta.index[meta.variant_id==x][0]) for x in ids}
def joint(zcol,variants):
 j=[idx[v] for v in variants];R=G[j]@G[j].T/n;inv=np.linalg.inv(R+np.eye(len(j))*1e-8);b=inv@meta[zcol].values[j];se=np.sqrt(np.diag(inv));zz=b/se
 return pd.DataFrame({'dataset':zcol,'model':'+'.join(variants),'variant':variants,'joint_z':zz,'joint_p':2*norm.sf(abs(zz))})
rows=[]
for zcol in ['asthma_z','eQTL_z']:
 rows+= [joint(zcol,['rs1805010','rs1110470','rs3785356']),joint(zcol,['rs1805010','rs1110470']),joint(zcol,['rs1805010','rs3785356']),
         joint(zcol,['rs1805010','rs3024664']),joint(zcol,['rs1801275','rs3024664'])]
out=pd.concat(rows,ignore_index=True);out.to_csv(O/'IL4R_coding_variant_conditional_models.csv',index=False)
print(out.to_string(index=False))
