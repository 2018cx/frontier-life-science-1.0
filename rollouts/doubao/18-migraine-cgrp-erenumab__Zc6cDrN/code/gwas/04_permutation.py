import gzip, sys, time
import pandas as pd, numpy as np
rng=np.random.default_rng(42)
G='/app/analysis/gwas'; RAW='/app/data/raw'
WINDOWS={
 'CALCA_CALCB':('11',14904997-250000,15083701+250000),
 'CALCRL':('2',187341946-250000,187448506+250000),
 'RAMP1':('2',237858893-250000,237923438+250000),
 'RAMP2':('17',42758447-250000,42763537+250000),
 'RAMP3':('7',45157648-250000,45208133+250000),
 'HTR1F':('3',87792548-250000,87993839+250000),
 'TRPM8':('2',233917373-250000,234019522+250000)}
K=300
def build_intervals(chrom_max):
    ivs=[]  # (chrom, lo, hi, kind, name)
    for name,(c,lo,hi) in WINDOWS.items(): ivs.append((c,lo,hi,'target',name))
    for name,(c,lo,hi) in WINDOWS.items():
        w=hi-lo; cmax=chrom_max[c]
        for k in range(K):
            a=rng.integers(1,max(2,cmax-w)); ivs.append((c,a,a+w,'rand',f'{name}_{k}'))
    by={}
    for c,lo,hi,kind,name in ivs: by.setdefault(c,[]).append((lo,hi,kind,name))
    for c in by: by[c].sort()
    return by
def scan(path, dataset, pcol, ccol, poscol):
    # first pass: chromosome maxima
    cmax={}
    with gzip.open(path,'rt') as f:
        hdr=f.readline().lstrip('#').strip().split('\t')
        for chunk in pd.read_csv(f,sep='\t',header=None,names=hdr,chunksize=1_000_000,usecols=[ccol,poscol,pcol]):
            for c,g in chunk.groupby(ccol):
                cmax[str(c)]=max(cmax.get(str(c),0),int(g[poscol].max()))
    by=build_intervals(cmax)
    minp={name:1.0 for c in by for _,_,kind,name in by[c]}
    nvar={name:0 for c in by for _,_,kind,name in by[c]}
    t0=time.time()
    with gzip.open(path,'rt') as f:
        hdr=f.readline().lstrip('#').strip().split('\t')
        for chunk in pd.read_csv(f,sep='\t',header=None,names=hdr,chunksize=1_000_000):
            for c,g in chunk.groupby(ccol):
                c=str(c)
                if c not in by: continue
                arr=by[c]; lo=np.array([x[0] for x in arr]); hi=np.array([x[1] for x in arr])
                pos=g[poscol].to_numpy(); pv=g[pcol].to_numpy()
                order=np.argsort(pos); pos=pos[order]; pv=pv[order]
                l_idx=np.searchsorted(pos,lo,side='left'); r_idx=np.searchsorted(pos,hi,side='right')
                for j in range(len(arr)):
                    if r_idx[j]>l_idx[j]:
                        seg=pv[l_idx[j]:r_idx[j]]
                        m=np.nanmin(seg)
                        if m<minp[arr[j][3]]: minp[arr[j][3]]=m
                        nvar[arr[j][3]]+=len(seg)
    rows=[]
    for name in WINDOWS:
        obs=minp[name]
        null=np.array([minp[f'{name}_{k}'] for k in range(K)])
        emp=(1+np.sum(null<=obs))/(K+1)
        rows.append(dict(dataset=dataset,locus=name,observed_minp=obs,
                         null_median=float(np.median(null)),empirical_p=emp,
                         n_rand_lt_obs=int(np.sum(null<obs))))
    pd.DataFrame(rows).to_csv(f'{G}/permutation_{dataset}.tsv',sep='\t',index=False)
    print(pd.DataFrame(rows).to_string(index=False)); print('elapsed',round(time.time()-t0,1),'s')
scan(f'{RAW}/finngen_R12_G6_MIGRAINE.gz','finngen','pval','chrom','pos')
scan(f'{RAW}/GCST90671940.h.tsv.gz','ukb','p_value','chromosome','base_pair_location')
