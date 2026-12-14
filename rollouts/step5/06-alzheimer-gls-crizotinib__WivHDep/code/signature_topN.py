from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
out=Path('analysis/results');common=pd.read_csv(out/'signature_reversal_common_genes.tsv',sep='\t',index_col=0)
drug=pd.read_csv(out/'GSE77320_crizotinib_gene_effects.tsv',sep='\t').set_index('gene')['log2fc'];drug2=pd.read_csv(out/'GSE62663_crizotinib_gene_effects.tsv',sep='\t').set_index('gene')['log2fc']
rows=[]
for sigcol in ['astro_braak_log2fc','brain_braak_slope']:
    for dname,dr in [('GSE77320',drug),('GSE62663',drug2)]:
        frame=pd.concat([common[sigcol].rename('ad'),dr.rename('drug')],axis=1).dropna();frame=frame[np.isfinite(frame).all(axis=1)];n=500
        if len(frame)<2*n:continue
        up=frame.nlargest(n,'ad').index;down=frame.nsmallest(n,'ad').index;score=dr.loc[down].mean()-dr.loc[up].mean();rng=np.random.default_rng(20261214);null=[]
        for _ in range(10000):
            perm=rng.permutation(frame.index);pu=perm[:n];pdn=perm[-n:];null.append(dr.loc[pdn].mean()-dr.loc[pu].mean())
        p=(1+np.sum(np.abs(null)>=abs(score)))/(1+len(null));rows.append(dict(ad_signature=sigcol,drug_dataset=dname,n_up=n,n_down=n,opposition_score=score,perm_p=p))
res=pd.DataFrame(rows);res.to_csv(out/'crizotinib_signature_top500.tsv',sep='\t',index=False);print(res.to_string(index=False))
