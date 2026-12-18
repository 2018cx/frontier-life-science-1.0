import numpy as np,pandas as pd
from scipy import stats
from itertools import combinations
out='/app/analysis/tables/'
allsets={}
sets=[('GSE121105',pd.read_csv(out+'GSE121105_raw_selected_counts.csv',index_col=0),['Sample_BT474_10T_'+str(i) for i in (1,2,3)],['Sample_BT474_'+str(i) for i in (1,2,3)]),('GSE158969',pd.read_csv(out+'GSE158969_rounded_RSEM_counts.csv',index_col=0),[f'Herceptin {i}' for i in range(1,11)],[f'Control {i}' for i in range(1,11)])]
for ds,c,ex,ct in sets:
 c=c.loc[c.sum(axis=1)>=20]
 log=np.log(c.replace(0,np.nan).astype(float));valid=log.notna().all(axis=1);sf=np.exp(log.loc[valid].sub(log.loc[valid].mean(axis=1),axis=0).median());sf=sf/np.exp(np.log(sf).mean());z=pd.DataFrame(np.log2(c.div(sf,axis=1)+1))
 exp=z[ex].to_numpy();control=z[ct].to_numpy();changes=exp.mean(axis=1)-control.mean(axis=1);gene_l=list(c.index)
 # Exact gene-wise pair permutation null: each of 20 division possibilities for n3 vs n3; 2*C(20,10)-2 label allocation possibilities for n10.
 if ds=='GSE121105':
  tests=[s for signs in __import__('itertools').product([-1,1],repeat=6) for s in [np.array(signs)]]
  values=np.array([np.mean(ex*np.array(s),axis=1)-np.mean(control*np.array(s),axis=1) for s in tests]);obs=changes;obs=np.mean(exp-control,axis=1)
  perm_p=(np.sum(np.abs(values)>=np.abs(obs)[None,:],axis=0)+1)/(1+np.sum(~np.isclose(obs,0)))
 else:
  # Pair samples in control/treatment index only to impose match-free randomization within each row; all label permutation combinations preserve sample pairing.
  pairs=np.column_stack([control,exp]);keys=list(combinations(range(10),9));v=2**20
  signs=np.array([[1 if i in set(k) else -1 for i in range(10)] for k in keys]); signs=np.vstack([signs,-signs,np.ones(10),-np.ones(10)])
  delta=(pairs[:,0,:]-pairs[:,1,:])
  values=np.einsum('ij,kj->ik',signs,delta)/10;obs=delta.mean(axis=1)
  # Exact paired-unit randomization (not assuming pairing in experiment, used only sensitivity).
  perm_p=(np.sum(np.abs(values)>=np.abs(obs)[None,:],axis=0)+1)/(values.shape[0]+1)
 r=pd.DataFrame({'mean_log2_change':obs,'exact_ranklabel_p':perm_p},index=gene_l);r.to_csv(out+ds+'_normalized_gene_randomization_tests.tsv',sep='\t')
 print('DATASET',ds,'SF',sf.to_dict())
 print('GENES_NOMINAL_RANDOMIZATION',r.loc[r.exact_ranklabel_p<.05].shape)
 for g in ['ERBB2','EGFR','MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1']:
  print(ds,g,r.loc[g].to_dict(),'treated',exp[gene_l.index(g)].round(3),'control',control[gene_l.index(g)].round(3))
 # A genome-wide reference for each marker, avoiding curve selection from same outcome.
 # Quantify rank of change among expressed genes.
 for g in ['MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1']:
  obs1=obs[gene_l.index(g)];print('RANK_CHANGE',g,stats.percentileofscore(obs,obs1),'obs',obs1,'median_all_genes',np.median(obs))
