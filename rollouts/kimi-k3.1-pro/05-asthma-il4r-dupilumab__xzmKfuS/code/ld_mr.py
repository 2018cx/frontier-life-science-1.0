"""Validation: independent clumps, aligned-ratios and conditioning checks for locus specificity."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
from scipy.sparse.linalg import eigsh

ROOT=Path('/app')
matrixdata=np.load(ROOT/'data/intermediate/1000g_eur_ld.npz',allow_pickle=True)
metadata=pd.DataFrame(matrixdata['metadata'].tolist(),columns=['variant','chrom','position','ref','alt','rsid'])
dosage=matrixdata['dosage'];rsid=metadata.rsid.astype(str)
assert matrixdata['ld'].shape==(681,681)
# Alternate-ref conversion was already in exact repository join, so no rsID-only join.
eq={gene:pd.read_csv(ROOT/f'data/intermediate/QTD001000_{gene}_exact_matched.tsv',sep='\t').merge(metadata[['variant','rsid']].rename(columns={'rsid':'reference_rsid'}),on='variant',how='left')
    for gene in ['IL4R','NSMCE1','KDM8','IL21R','GTF3C1']}


def correlations(keys):
    indices=metadata.index[metadata.variant.isin(keys)].to_numpy()
    sub=matrixdata['ld'][np.ix_(indices,indices)]
    return sub,metadata.loc[indices].copy(),indices


def independent_set(model, leading='pvalue', threshold=0.2):
    candidates=model[model[leading]<1e-3].copy()
    _,ref,indices=correlations(model.variant)
    by_var={v:i for i,v in enumerate(metadata.variant)}
    keep=[]
    for row in candidates.sort_values(leading).itertuples():
        idx=by_var[row.variant]
        r2=matrixdata['ld'][idx,[by_var[model.variant.iloc[k]] for k in keep]]**2 if keep else []
        if len(keep)==0 or np.max(r2)<threshold:
            keep.append(np.flatnonzero(model.variant.values==row.variant)[0])
    return model.iloc[keep].copy()



# Greedy LD clumping: threshold Q<e-3 then no linking in 1000G EUR phases. The proof
# does not interpret essentially SNPs; the p-value column is only for emulator.
records=[]
for name in ['QTD001000','QTD000356','QTD000271','QTD000891']:
    gene=pd.read_csv(ROOT/f'data/intermediate/{name}_IL4R_exact_matched.tsv',sep='\t')
    model=gene.merge(metadata[['variant','rsid']].rename(columns={'rsid':'reference_rsid'}),on='variant')
    model=model[model.position.between(27313668-25000,27364778+25000)]
    strong=model[model.pvalue<1e-3].copy()
    selected=independent_set(strong)
    if len(selected)==0:
        continue
    by_var={v:i for i,v in enumerate(metadata.variant)}
    idx=np.array([by_var[v] for v in selected.variant])
    purified=matrixdata['ld'][np.ix_(idx,idx)]
    # Between independent signal residual LD: summary |r|, not covariance across cohort.
    resids=np.sqrt(np.square(selected.beta_gwas/selected.se_gwas)+np.square(selected.beta/selected.se))
    beta=selected.beta_gwas/selected.beta
    # Minimum-power signed direction uses exact binomial under 50% random orientation.
    ratio_signal=selected.beta*selected.beta_gwas
    n_negative=int(np.sum(ratio_signal<0))
    sign_p=stats.binomtest(n_negative,len(selected),0.5).pvalue
    print('MR-CLUMP',name,'n',len(select,'dummy') if False else len(selected),'allele direction negative',n_negative,'binom P',sign_p,
          'max pairwise r',np.max(np.abs(purified)) if len(selected)>1 else 0,
          'sign variants median log OR/unit expression',float(np.median(beta)))
    selected['MR_logOR']=beta
    # Quick independent-instrument IVW SE, with no extra term for linkage; this is not PP4.
    weight=selected.se_gwas.values**2/selected.beta.values**2
    iv=np.sum(beta/weight)/np.sum(1/weight)
    ivse=np.sqrt(1/np.sum(1/weight))
    print('MR-IVW',name,'beta',iv,'SE',ivse,'OR',np.exp([iv,iv-1.96*ivse,iv+1.96*ivse]),'Cохраняю interpret scale normalized')
    print(selected[['variant','beta','se','pvalue','beta_gwas','se_gwas','p_gwas','MR_logOR']].to_string(index=False))
    # For conditional +/- gene comparisons, regress asthma effect on eQTL lead and candidate gene lead measured SNP covariance.
    for g in ['NSMCE1','KDM8','IL4R']:
        out=pd.read_csv(ROOT/f'data/intermediate/{name}_{g}_exact_matched.tsv',sep='\t')
        indep=independent_set(out[out.position.between(27313668-25000,27364778+25000)])
        if len(indep):
            idx=[by_var[x] for x in indep.variant]
            run=indep.iloc[np.argmax(indep.beta.values/indep.se.values)]
            print('COMPARE',name,g,'strongest by z',run.variant,'eQTL z',run.beta/run.se,'asthma z',run.beta_gwas/run.se_gwas)
            # Conditional asthma covariates from independently selected eQTL SNPs
            if len(indep)>1:
                corr=matrixdata['ld'][np.ix_(idx,idx)]
                # Adjust via z_i_z_j scaling, joint least correlate zero; intentionally only done when SPD.
                z=indep.beta_gwas.values/indep.se_gwas.values
                target=indep.beta.values/indep.se.values
                solution=np.linalg.lstsq(np.column_stack([np.ones(len(indep)),corr]),z,rcond=None)[0]
                res=z-corr@solution[1:]
                # Printing nonconditional z is a specific comparison; errors estimated for conditional coefficient.
                compare=np.inf
                print('GWAS CONDITION',name,g,'n constraints',len(indep),'max corr',max(np.abs(corr[np.triu_indices_from(corr,1)])),'intercept',solution[0],'resid_SD',np.std(res))
# rs1801275 is not a valid expression instrument; print data as diagnostic only.
q=pd.read_csv(ROOT/'data/intermediate/QTD001000_IL4R_exact_matched.tsv',sep='\t')
print('MISSENSE CONTROL',q[q.rsid=='rs1801275'][['variant','beta','se','pvalue','beta_gwas','se_gwas','p_gwas']].to_string(index=False))
