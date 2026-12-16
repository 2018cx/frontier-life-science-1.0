import gzip, io, re, json, math
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

OUT='/app/analysis/tables'; OUTL='/app/analysis/logs'

def parse_gse132903():
    f='/app/data/raw/GSE132903_Non-normalized_data.txt.gz'
    with gzip.open(f,'rt') as h: lines=h.readlines()
    d=pd.read_csv(io.StringIO(''.join(lines)),sep='\t',skiprows=4,low_memory=False).set_index('ID_REF')
    with gzip.open('/app/data/raw/GSE132903_series_matrix.txt.gz','rt') as h: sl=h.readlines()
    def sr(prefix, sub=None):
        for l in sl:
            if l.startswith(prefix) and (sub is None or sub in l):
                return [x.strip('"') for x in l.rstrip().split('\t')[1:]]
    title=sr('!Sample_title'); dx=sr('!Sample_characteristics_ch1','diagnosis:'); sex=sr('!Sample_characteristics_ch1','Sex:'); age=sr('!Sample_characteristics_ch1','expired_age')
    meta=pd.DataFrame({'title':title,'dx':dx,'sex':sex,'age':age})
    meta['col']=meta.title.str.replace('middle_temporal_gyrus_','',regex=False)
    meta['AD']=(meta.dx=='diagnosis: AD').astype(int)
    meta['female']=(meta.sex=='Sex: female').astype(int)
    meta['age_y']=meta.age.str.extract(r'(\d+)').astype(float)
    assert set(meta.col)==set(d.columns), (len(set(meta.col)&set(d.columns)),list(set(meta.col)^set(d.columns))[:5])
    d=d[meta.col]
    return d,meta

def regress_all(counts, meta, design, coef_idx, cov_names):
    # counts: genes x samples; log2(count+1), per-gene OLS robust HC3 for statistics
    L=np.log2(counts.values.astype(float)+1)
    res=[]; pvals=[]
    X=design
    for i in range(L.shape[0]):
        y=L[i]
        if np.nanstd(y)==0: res.append((0,0));pvals.append(1);continue
        r=sm.OLS(y,X).fit(cov_type='HC3')
        res.append((r.params[coef_idx],r.tvalues[coef_idx]));pvals.append(r.pvalues[coef_idx])
    q=multipletests(np.array(pvals),method='fdr_bh')[1]
    out=pd.DataFrame({'ID':counts.index,'effect':[x[0] for x in res],'t':[x[1] for x in res],'p':pvals,'fdr':q})
    return out,L

def run132903():
    d,m=parse_gse132903()
    X=np.column_stack([np.ones(len(m)),m.AD,m.female,m.age_y.fillna(m.age_y.median())])
    out,L=regress_all(d,m,X,1,['AD','female','age'])
    # MAPT probe isolations from GPL10558
    ann=pd.read_csv('/app/data/raw/GPL10558.annot.gz',sep='\t',skiprows=28,low_memory=False)
    mapt_ids=ann.loc[ann['Gene symbol']=='MAPT','ID'].tolist()
    out['is_MAPT_probe']=out.ID.isin(mapt_ids)
    out['MAPT_probe_label']=out.ID.map(ann.set_index('ID')['Gene Symbol'])
    out.to_csv(OUT+'/gse132903_AD_vs_ND_mapt_annotated_probes.csv',index=False)
    # report rank and values
    mapt_rows=out[out.is_MAPT_probe].copy()
    mapt_rows['mean_log2_AD']=[L.loc[i][m.AD.values==1].mean() for i in mapt_rows.ID]
    mapt_rows['mean_log2_ND']=[L.loc[i][m.AD.values==0].mean() for i in mapt_rows.ID]
    print('GSE132903 n=',len(m),'AD=',m.AD.sum(),'ND=',len(m)-m.AD.sum(),'age missing=',m.age_y.isna().sum(),'sex table\n',pd.crosstab(m.dx,m.sex))
    print('MAPT probes:\n',mapt_rows[['ID','mean_log2_AD','mean_log2_ND','effect','t','p','fdr']].to_string(index=False))
    # rank among tested
    out['rank']=(out.p.rank(method='min')); out['rank_effect']=out.effect.abs().rank(method='min',ascending=False)
    print('MAPT ranks:',mapt_rows.assign(rank=out.loc[out.is_MAPT_probe,'p'].rank().values).to_string(index=False))
    return d,m,out,L

def parse_125583_sample(path):
    with gzip.open(path,'rt') as h:
        df=pd.read_csv(h,sep='\t',comment='#')
    # rows: ID_REF numeric, VALUE RPKM, count
    return df.set_index('ID_REF')['VALUE']

def run125583_mapt():
    # Get one sample to see number IDs, bulk is per sample files; download 289 files in parallel not needed? Need MAPT ID mapping absent from GPL annotation.
    # local sample gives rows; check dimension and IDs.
    s=parse_125583_sample('/tmp/sample1.tsv.gz'); print('125583 sample rows',len(s),'ID min/max',s.index.min(),s.index.max(),'head',s.head(3).to_dict())

if __name__=='__main__':
    run132903()
    run125583_mapt()
