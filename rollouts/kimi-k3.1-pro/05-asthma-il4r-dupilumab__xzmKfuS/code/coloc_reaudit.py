"""Corrected five-hypothesis approximate-Bayesian colocalization sensitivity.
It reports probabilistic locus sharing, NOT causation or exclusivity over genes.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path('/app')


def lse(x):
    x=np.asarray(x,dtype=float).reshape(-1)
    m=np.max(x)
    return m+np.log(np.sum(np.exp(x-m)))


def abf(beta,se,variance):
    v=np.asarray(se,dtype=float)**2
    prior=np.full(len(beta),variance)
    return -0.5*np.log1p(prior/v)+0.5*(np.asarray(beta)/np.asarray(se))**2*(prior/(v+prior))


def coloc(beta1,se1,beta2,se2,p1=1e-4,p2=1e-4,p12=1e-5):
    # Prior probabilities H1: no causal/H1 one causal, etc. Use canonical H0=1; H1/2
    # one signal with prior p1/p2 per variant, H3=p1*p2 per ordered pair, H4=p12 per variant.
    n=len(beta1)
    l1=abf(beta1,se1,0.09)
    l2=abf(beta2,se2,0.09)
    h0=0.0
    h1=np.log(p1)+lse(l1)
    h2=np.log(p2)+lse(l2)
    h3=np.log(p1)+np.log(p2)+np.log(np.maximum(0,np.exp(lse(l1)+lse(l2))-np.exp(lse(l1+l2))))
    h4=np.log(p12)+lse(l1+l2)
    scores=np.array([h0,h1,h2,h3,h4])
    pp=np.exp(scores-lse(scores))
    return pp


def test_hand_numeric():
    # Exact and independent associations must respectively favor sharing and separate.
    tests=[('shared',dict(beta1=[4.,0.],se1=[1.,1.],beta2=[4.,0.],se2=[1.,1.])),
           ('distinct',dict(beta1=[4.,0.],se1=[1.,1.],beta2=[0.,4.],se2=[1.,1.])),
           ('null',dict(beta1=[0.,0.],se1=[1.,1.],beta2=[0.,0.],se2=[1.,1.]))]
    for name,args in tests:
        p=coloc(**args)
        print('TOY',name,p,flush=True)
        np.testing.assert_allclose(p.sum(),1)
        if name=='shared':assert p[4]>p[3]
        if name=='distinct':assert p[3]>p[4]
        if name=='null':assert p[0]>0.9


if __name__=='__main__':
    rows=[]
    for identifier in ['QTD001000','QTD000356','QTD000271','QTD000891']:
        for gene in ['KDM8','NSMCE1','IL4R','IL21R','GTF3C1']:
            frame=pd.read_csv(ROOT/f'data/intermediate/{identifier}_{gene}_exact_matched.tsv',sep='\t')
            assert not frame.variant.duplicated().any()
            for scope,mask in [('2Mb',np.ones(len(frame),dtype=bool)),('IL4R_gene_25kb',frame.position.between(27288668,27389778).to_numpy())]:
                part=frame[mask]
                probabilities=coloc(part.beta.values,part.se.values,part.beta_gwas.values,part.se_gwas.values)
                row=dict(zip(['PP0','PP1_eQTL_only','PP2_GWAS_only','PP3_different','PP4_shared'],probabilities))
                row.update({'dataset':identifier,'gene':gene,'scope':scope,'n':len(part)})
                rows.append(row)
                print(row,flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'data/intermediate/coloc_reaudit.tsv',sep='\t',index=False)
