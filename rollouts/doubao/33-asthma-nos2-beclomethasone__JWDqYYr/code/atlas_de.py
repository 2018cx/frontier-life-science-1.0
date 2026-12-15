import sys, json, re, glob, os
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import xml.etree.ElementTree as ET

def load_config(path):
    root=ET.parse(path).getroot()
    groups={}
    for ag in root.iter('assay_group'):
        groups[ag.attrib['id']]={'label':ag.attrib['label'],
                                 'assays':[a.text for a in ag.iter('assay')]}
    return groups

def load_matrix(path):
    skip=0
    with open(path) as fh:
        line=fh.readline()
        while line.startswith('#'):
            skip+=1; line=fh.readline()
    df=pd.read_csv(path, sep='\t', skiprows=skip, low_memory=False)
    df=df.rename(columns={df.columns[0]:'ensg', df.columns[1]:'symbol'})
    if 'DesignElementAccession' in df.columns:
        df=df.drop(columns=['DesignElementAccession'])
    # some rows may be duplicated ensg (multi-platform probes); keep highest mean
    df=df.set_index('ensg')
    sample_cols=[c for c in df.columns if c!='symbol']
    df[sample_cols]=df[sample_cols].apply(pd.to_numeric, errors='coerce')
    df=df.loc[~df.index.duplicated(keep='first')]
    return df, sample_cols

def main(expdir, outprefix):
    cfg=glob.glob(f'{expdir}/*configuration.xml')[0]
    groups=load_config(cfg)
    mat=glob.glob(f'{expdir}/*normalized-expressions.tsv') + glob.glob(f'{expdir}/*raw-counts.tsv')
    mat=[m for m in mat if not m.endswith('.undecorated')]
    is_counts=any('raw-counts' in m for m in mat)
    df,samples=load_matrix(mat[0])
    # log2 transform counts for t-test framework
    if is_counts:
        lib=df[samples].sum(axis=0)
        log=np.log2(df[samples].div(lib, axis=1)*1e6 + 0.5)
    else:
        log=df[samples]
    label_of={s:g['label'] for g in groups.values() for s in g['assays']}
    keep=[s for s in samples if s in label_of]
    log=log[keep]
    res={'experiment':os.path.basename(expdir),'type':'counts(log2CPM)' if is_counts else 'microarray(log2)',
         'groups':{g['label']:len([s for s in g['assays'] if s in keep]) for g in groups.values()}}
    # per-gene Welch tests for each contrast (ordered pairs)
    labels=sorted(set(label_of[s] for s in keep))
    def cols(lab): return [s for s in keep if label_of[s]==lab]
    summary={}
    for lab in labels:
        summary[lab]={'n':len(cols(lab)),'mean_NOS2':float(log.loc['ENSG00000007171', cols(lab)].mean())}
    res['NOS2_group_means']=summary
    contrasts=[]
    for i,a in enumerate(labels):
        for b in labels[i+1:]:
            contrasts.append((a,b))
    gene_p={}
    for a,b in contrasts:
        ca,cb=cols(a),cols(b)
        ta=stats.ttest_ind(log[ca], log[cb], axis=1, equal_var=False, nan_policy='omit')
        p=np.where(np.isnan(ta.pvalue),1.0,ta.pvalue)
        gene_p[f'{b}__vs__{a}']=p
        d=log[cb].mean(axis=1)-log[ca].mean(axis=1)
        n1,n2=len(ca),len(cb)
        pooled=np.sqrt(((n1-1)*log[ca].var(axis=1)+(n2-1)*log[cb].var(axis=1))/(n1+n2-2))
        cohens=d/pooled
        nos='ENSG00000007171'
        order=np.argsort(p)
        rank=int(np.where(log.index[order]==nos)[0][0])+1
        res.setdefault('contrasts',[]).append({'contrast':f'{b} vs {a}',
            'NOS2_delta_log2':float(d[nos]),'NOS2_cohens_d':float(cohens[nos]),
            'NOS2_p':float(p[list(log.index).index(nos)]),
            'NOS2_rank_of_%d_genes'%len(log):rank,
            'n_FDR05_NOS2passes':int(((multipletests(p,method='fdr_bh')[1]<0.05)).sum())})
    # NOS2 symbol check
    res['NOS2_symbol']=str(df.loc['ENSG00000007171','symbol']) if 'ENSG00000007171' in df.index else 'MISSING'
    # ordered severity trend if labels match expected
    order_map={'normal':0,'healthy':0,'mild-moderate asthma':1,'severe asthma':2,'asthma':1}
    if set(labels)>= {'normal','severe asthma'}:
        score=pd.Series({s:order_map.get(label_of[s],np.nan) for s in keep})
        rho=stats.spearmanr(score.values, log.loc['ENSG00000007171',keep].values)
        res['NOS2_spearman_vs_severity']={'rho':float(rho.statistic),'p':float(rho.pvalue)}
    with open(outprefix+'.json','w') as fh: json.dump(res,fh,indent=1)
    print(json.dumps(res,indent=1))
if __name__=='__main__':
    main(sys.argv[1], sys.argv[2])
