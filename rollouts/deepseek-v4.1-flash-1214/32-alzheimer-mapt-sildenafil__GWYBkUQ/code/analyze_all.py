import os,re,gzip,json,math,io
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from sklearn.metrics import roc_auc_score

OUT='/app/analysis/tables'; LOG='/app/analysis/logs'
logf=open(LOG+'/analysis_all.log','w')
def log(*x):
 s=' '.join(str(z) for z in x); print(s); logf.write(s+'\n');logf.flush()

def read_series_matrix(f):
    meta={}; tables=[]
    with gzip.open(f,'rt',errors='replace') as h:
        in_tab=False; header=None; rows=[]
        for l in h:
            if l.startswith('!Sample_'):
                k,rest=l.rstrip().split('\t',1); vals=[x.strip('"') for x in rest.split('\t')]
                meta.setdefault(k,[]).append(vals)
            elif l.startswith('!series_matrix_table_begin'): in_tab=True
            elif l.startswith('!series_matrix_table_end'):
                if rows:tables.append(pd.DataFrame(rows,columns=header));rows=[]
                in_tab=False
            elif in_tab:
                vals=[x.strip('"') for x in l.rstrip('\n').split('\t')]
                if header is None:header=vals
                else:rows.append(vals)
    return meta,tables

def meta_row(meta,key,sub=None):
    for vals in meta.get(key,[]):
        if sub is None or any(sub in x for x in vals):return vals
    return None

def bh(p):
    return multipletests(np.asarray(p,float),method='fdr_bh')[1]

# ---------- GSE132903 ----------
def run_gse132903():
    meta,tabs=read_series_matrix('/app/data/raw/GSE132903_series_matrix.txt.gz')
    title=meta['!Sample_title'][0]; gsm=meta['!Sample_geo_accession'][0]
    ch=meta['!Sample_characteristics_ch1']
    dx=next(v for v in ch if 'diagnosis' in v[0]); sex=next(v for v in ch if v[0].startswith('Sex')); age=next(v for v in ch if v[0].startswith('expired_age'))
    m=pd.DataFrame({'gm':gsm,'title':title,'dx':dx,'sex':sex,'age':age})
    m['AD']=(m.dx=='diagnosis: AD').astype(int);m['female']=(m.sex=='Sex: female').astype(int);m['age_y']=m.age.str.extract(r'(\d+)').astype(float)
    X=np.column_stack([np.ones(len(m)),m.AD,m.female,m.age_y.fillna(m.age_y.median())])
    exp=tabs[0].set_index('ID_REF').astype(float)
    # series matrix includes normalized log expression; not raw. Also use supplemental nonnormalized on original sample columns
    # align normalized samples by order already identical
    L=exp.values
    B=np.linalg.lstsq(X,L,rcond=None)[0]; resid=L-X@B; df=len(m)-X.shape[1]
    sigma=np.sqrt((resid**2).sum(0)/df); invXtX=np.linalg.inv(X.T@X)
    se=sigma*np.sqrt(invXtX[1,1]); t=B[1]/se
    from scipy.stats import t as tdist
    p=2*tdist.sf(abs(t),df); q=bh(p)
    res=pd.DataFrame({'probe':exp.index,'log2FC_AD':B[1],'t':t,'p':p,'fdr':q}).sort_values('p')
    ann=pd.read_csv('/app/data/raw/GPL10558.annot.gz',sep='\t',skiprows=28,low_memory=False)
    ann=ann.set_index('ID')
    res['symbol']=res.probe.map(ann['Gene symbol']);res['entrez']=res.probe.map(ann['Gene ID'])
    res.to_csv(OUT+'/GSE132903_AD_vs_ND_all_probes.csv',index=False)
    mapt=res[res.symbol=='MAPT'].copy()
    mapt['mean_AD']=[L[np.where(exp.index==r.probe)[0][0],m.AD.values==1].mean() for _,r in mapt.iterrows()]
    mapt['mean_ND']=[L[np.where(exp.index==r.probe)[0][0],m.AD.values==0].mean() for _,r in mapt.iterrows()]
    mapt['rank_p']=mapt.p.rank(method='min');mapt['rank_t']=mapt.t.abs().rank(ascending=False,method='min')
    mapt.to_csv(OUT+'/GSE132903_MAPT_probes.csv',index=False)
    log('### GSE132903 normalized matrix');log('n',len(m),'AD',m.AD.sum(),'ND',(1-m.AD).sum(),'age missing',m.age_y.isna().sum());log(pd.crosstab(m.dx,m.sex).to_string())
    log('MAPT probes');log(mapt[['probe','mean_AD','mean_ND','log2FC_AD','t','p','fdr','rank_p','rank_t']].to_string(index=False))
    log('Top 20 AD-associated probes');log(res.head(20)[['probe','symbol','log2FC_AD','t','p','fdr']].to_string(index=False))
    # correlation of MAPT across samples vs expression tau-related probes, report Spearman
    # create tau-signature score using co-expression across all samples with MAPT probes, genes among top 50 |r|
    # robust: for each probe correlate with mean MAPT probe expression
    mapt_mean=L[np.where(res.symbol=='MAPT')[0]].mean(0)
    # use rank corr in vectorized way
    rm=np.corrcoef(L,mapt_mean)[:-1,-1]
    topidx=np.argsort(-abs(rm))[:31]
    log('Top probes positively correlated with MAPT expression across 195 MTG samples:')
    rr=res.iloc[topidx][['probe','symbol','log2FC_AD','p','fdr']].copy();rr['r_MAPT']=rm[topidx];log(rr.to_string(index=False))
    log('MAPT-expression correlation stats: median r all',np.median(rm),'mean',rm.mean(),'n|r|>.3',int((abs(rm)>.3).sum()))
    log('MAPT probe correlations across samples:');log(pd.DataFrame(np.corrcoef(L[np.where(res.symbol=='MAPT')[0]]),columns=mapt.probe,index=mapt.probe).round(3).to_string())

# ---------- GSE106241 ----------
def parse_gse106241():
    f='/app/data/raw/GSE106241_family.soft.gz'
    with gzip.open(f,'rt',errors='replace') as h: lines=h.readlines()
    pi=next(i for i,l in enumerate(lines) if l.startswith('!platform_table_begin'))
    pe=next(i for i,l in enumerate(lines[pi+1:],pi+1) if l.startswith('!platform_table_end'))
    plat=pd.read_csv(io.StringIO(''.join(lines[pi+1:pe])),sep='\t')
    p_map=plat.set_index('ID')['GeneSymbol'].to_dict()
    starts=[i for i,l in enumerate(lines) if l.startswith('^SAMPLE')]
    all_x={}; info=[]
    for si in starts:
        en=next((j for j in range(si+1,len(lines)) if lines[j].startswith(('^SAMPLE','^END'))),len(lines))
        title=next(lines[j].split('=',1)[1].strip() for j in range(si,en) if lines[j].startswith('!Sample_title'))
        chars=[lines[j].split('=',1)[1].strip() for j in range(si,en) if lines[j].startswith('!Sample_characteristics_ch1')]
        d={}
        for c in chars:
            if ': ' in c:k,v=c.split(': ',1);d[k]=v
        tb=next(j for j in range(si,en) if lines[j].startswith('!sample_table_begin'))
        te=next(j for j in range(tb+1,en) if lines[j].startswith('!sample_table_end'))
        arr=pd.read_csv(io.StringIO(''.join(lines[tb+1:te])),sep='\t').set_index('ID_REF')['VALUE']
        all_x[title]=arr.astype(float);info.append({'sample':title,'braak':d.get('braak stage'),'age':d.get('age'),'sex':d.get('sex (1= female, 2= male)'),'rnaq':d.get('rna quality'),'APOE':d.get('apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)'),'ab42':d.get('amyloid-beta 42 levels')})
    return plat,p_map,all_x,pd.DataFrame(info)
def run_gse106241():
    plat,p_map,all_x,m=parse_gse106241()
    Xmat=pd.DataFrame(all_x).T
    m['braak']=pd.to_numeric(m.braak,errors='coerce');m['age']=pd.to_numeric(m.age,errors='coerce');m['sex']=pd.to_numeric(m.sex,errors='coerce');m['rnaq']=pd.to_numeric(m.rnaq,errors='coerce');m['ab42']=pd.to_numeric(m.ab42,errors='coerce')
    log('### GSE106241 exon array');log('n',len(m),'braak counts',m.braak.value_counts().sort_index().to_dict(),'age missing',m.age.isna().sum(),'ab42 nonmissing',m.ab42.notna().sum())
    # log transform quantified signals
    L=np.log2(Xmat.values+1)
    mapt_probes=[p for p in Xmat.columns if p_map.get(p)=='MAPT']
    log('MAPT probes',len(mapt_probes))
    # per-probe: Spearman with Braak (all), linear regression Braak adjusted age,sex,RIN; and correlation with amyloid
    rows=[]
    for p in Xmat.columns:
        y=L[:,Xmat.columns.get_loc(p)] if False else L[:,list(Xmat.columns).index(p)]
        r,pr=stats.spearmanr(m.braak.values,y,nan_policy='omit')
        valid=~np.isnan(m.braak.values)&~np.isnan(m.age.values)&~np.isnan(m.sex.values)&~np.isnan(m.rnaq.values)
        Z=np.column_stack([np.ones(valid.sum()),m.braak.values[valid],m.age.values[valid],m.sex.values[valid],m.rnaq.values[valid]])
        try:
            fit=sm.OLS(y[valid],Z).fit(cov_type='HC3'); b=fit.params[1];t=fit.tvalues[1];pv=fit.pvalues[1]
        except Exception:b=t=pv=np.nan
        rb,pb=stats.spearmanr(m.braak.values[valid],y[valid]) if p_map.get(p)=='MAPT' else (np.nan,np.nan)
        rows.append((p,p_map.get(p),r,pr,b,t,pv))
    out=pd.DataFrame(rows,columns=['probe','symbol','spearman_rho_braak','spearman_p','beta_beta_adj','t_braak_adj','p_braak_adj'])
    out['q_spearman']=bh(out.spearman_p);out['q_adj']=bh(out.p_braak_adj)
    out=out.sort_values('spearman_p');out.to_csv(OUT+'/GSE106241_braak_all_probes.csv',index=False)
    mm=out[out.symbol=='MAPT'].copy();mm['braak_mean_by_stage']=''
    for idx,a in m.iterrows(): pass
    stage_means=[]
    for st in range(7):
        ids=m.index[m.braak==st]
        stage_means.append((st,len(ids),L[np.ix_(ids,[list(Xmat.columns).index(p) for p in mapt_probes])].mean() if len(ids) else np.nan))
    log('MAPT probe results');log(mm[['probe','spearman_rho_braak','spearman_p','q_spearman','beta_beta_adj','t_braak_adj','p_braak_adj','q_adj']].to_string(index=False))
    log('MAPT mean log2 signal by Braak stage (mean across probes):');
    for st,n,val in stage_means:log(st,n,round(float(val),3) if not np.isnan(val) else val)
    # Test strongest probe against stage categorical F and Cochran-Armitage-like linear; adjusted
    strong=mm.iloc[0].probe; y=L[:,list(Xmat.columns).index(strong)];
    groups=[y[m.braak.values==st] for st in range(7)]; F,pF=stats.f_oneway(*groups)
    r,p=stats.spearmanr(m.braak.values,y);log('strongest MAPT',strong,'Spearman',r,p,'ANOVA F',F,pF)
    # number significant by Braak among all probes
    log('all probes Spearman p<0.05',int((out.spearman_p<0.05).sum()),'of',len(out),'FDR<0.05',int((out.q_spearman<0.05).sum()))
    # correlation MAPT probe with amyloid42
    amap=[]
    for p in mapt_probes:
        y=L[:,list(Xmat.columns).index(p)];valid=~np.isnan(m.ab42.values);amap.append((p,stats.spearmanr(m.ab42.values[valid],y[valid])))
    log('MAPT vs amyloid42 unadj',amap)
    # save sample map
    m.to_csv(OUT+'/GSE106241_samples.csv',index=False)

# ---------- GSE226901 ----------
def run_gse226901():
    counts=pd.read_csv('/app/data/raw/GSE226901_counts.txt.gz',sep='\t',index_col=0)
    # map Ensembl IDs without version to external? raw counts IDs ENSG version; MAPT ENSG00000186868
    counts.index=[re.sub(r'\.\d+$','',x) for x in counts.index]
    meta,tabs=read_series_matrix('/app/data/raw/GSE226901_series_matrix.txt.gz')
    title=meta['!Sample_title'][0];ch=meta['!Sample_characteristics_ch1']
    path=next(v for v in ch if any('pathology:' in x for x in v)); stype=next(v for v in ch if any('sample type:' in x for x in v));sex=next(v for v in ch if any('Sex:' in x for x in v));apoe=next(v for v in ch if any('apoe' in x for x in v))
    m=pd.DataFrame({'title':title,'path':path,'stype':stype,'sex':sex,'apoe':apoe})
    cols=[x for x in counts.columns if x in set(m.title)]
    m=m.set_index('title').loc[cols]
    # filter real tissue samples only
    keep=(m.path!='pathology: technical control sample')
    # locations: tangle vs far within AD donors, plaque/close/far
    m['AD']=(m.path=='pathology: AD').astype(int);m['female']=(m.sex=='Sex: F').astype(int);m['apoe4']=m.apoe.isin(['apoe status: 44','apoe status: 34']).astype(int)
    counts=counts[cols]; L=np.log2(counts.values.astype(float)+1)
    # paired comparison tangle vs far for each donor, repeated measures donor fixed effects; and tangle vs plaque/close
    # donor id from title e.g. AD9_tangle; CTRL4 no location
    m['donor']=m.index.str.extract(r'^(AD\d+|CTRL\d+)')[0].values;m['loc']=m.index.str.split('_').str[-1].values
    log('### GSE226901 LCM spatial RNAseq');log('samples',len(m),'AD',m.AD.sum(),'CTRL',(m.path=='pathology: CTRL').sum(),'locs',m.loc.value_counts().to_dict())
    # paired tangle vs far in donors with both; use donor fixed effects (remove donor mean), HC3
    paired=m[(m.AD==1)&m['loc'].isin(['tangle','far'])].copy()
    log('paired donors tangle-vs-far samples',len(paired),'donors',paired.donor.nunique(),paired.groupby('donor').loc.apply(lambda x: ','.join(x)).to_dict())
    # paired logFC per donor: tangle-far for each gene
    diffs=[]; donors=[]
    for d,g in paired.groupby('donor'):
        if set(g['loc'])=={'tangle','far'} and 'tangle' in g['loc'].values:
            tt=counts[g.index[g['loc']=='tangle'].tolist()[0]]; ff=counts[g.index[g['loc']=='far'].tolist()[0]]
            diffs.append(np.log2(tt+1)-np.log2(ff+1));donors.append(d)
    D=np.array(diffs)
    tt_stats=stats.ttest_1samp(D,0,axis=0,nan_policy='omit'); p=tt_stats.pvalue;q=bh(p); eff=D.mean(0)
    out=pd.DataFrame({'gene':counts.index,'mean_log2FC_tangle_vs_far':eff,'t':tt_stats.statistic,'p':p,'fdr':q}).sort_values('p')
    out.to_csv(OUT+'/GSE226901_tangle_vs_far_paired.csv',index=False)
    log('MAPT tangle vs far by donor',[(donors[i],round(float(D[i,list(counts.index).index('ENSG00000186868')]),3)) for i in range(len(donors))])
    row=out[out.gene=='ENSG00000186868'];log('MAPT paired tangle vs far');log(row.to_string(index=False));log('rank t by abs',int(row['t'].abs().iloc[0]),'rank n',len(out),'p',row.p.iloc[0],'fdr',row.fdr.iloc[0])
    # compare locations within AD, unpaired donor-adjusted? Use paired all locs vs far per donor if available
    loc_rows=[]
    for loc in ['plaque','close','tangle']:
        dif=[];dons=[]
        for d,g in m[m.AD==1].groupby('donor'):
            if loc in g['loc'].values and 'far' in g['loc'].values:
                dif.append(np.log2(counts[g.index[g['loc']==loc].iloc[0]]+1)-np.log2(counts[g.index[g['loc']=='far'].iloc[0]]+1));dons.append(d)
        D2=np.array(dif);tt=stats.ttest_1samp(D2,0,axis=0,nan_policy='omit');p2=tt.pvalue;q2=bh(p2)
        j=list(counts.index).index('ENSG00000186868');loc_rows.append((loc,len(dif),D2[:,j].mean(),tt.statistic[j],tt.pvalue[j],q2[j]))
    log('MAPT location vs far paired within donor');log(pd.DataFrame(loc_rows,columns=['loc','n_donors','MAPT_log2FC','t','p','fdr']).to_string(index=False))

# ---------- GSE148822 ----------
def run_gse148822():
    counts=pd.read_csv('/app/data/raw/GSE148822_counts_neun.csv.gz',sep=';',index_col=0)
    meta,tabs=read_series_matrix('/app/data/raw/GSE148822_series_matrix.txt.gz')
    title=meta['!Sample_title'][0];ch=meta['!Sample_characteristics_ch1']
    dx=next(v for v in ch if 'clinical diagnosis' in v[0]);reg=next(v for v in ch if v[0].startswith('region:'))
    # bulk single-nuclei enucleated NeuN+ data
    idx=[i for i,x in enumerate(title) if x.startswith('bulk_') and x.endswith('_neun')]
    names=['bulk_'+x for x in counts.columns]
    mapidx={title[i]:dx[i] for i in range(len(title))};mapreg={title[i]:reg[i] for i in range(len(title))}
    assert all(x in mapidx for x in names)
    ad=np.array([mapidx[x].endswith(': AD') for x in names],float);region=np.array([mapidx[x].endswith('temporal cortex') for x in names],float); X=np.column_stack([np.ones(len(ad)),ad,region])
    # use only protein coding genes? records all. log2 counts, HC3
    L=np.log2(counts.values.astype(float)+1);B=np.linalg.lstsq(X,L.T,rcond=None)[0];resid=L.T-X@B;df=len(ad)-3;se=np.sqrt((resid**2).sum(0)/df)*np.sqrt(np.linalg.inv(X.T@X)[1,1]);tt=B[1]/se;p=2*stats.t.sf(abs(tt),df);q=bh(p)
    out=pd.DataFrame({'gene':counts.index,'log2FC_AD':B[1],'t':tt,'p':p,'fdr':q}).sort_values('p');out.to_csv(OUT+'/GSE148822_NeuN_bulk_AD_vs_CTRL.csv',index=False)
    row=out[out.gene=='ENSG00000186868'];j=list(counts.index).index('ENSG00000186868')
    log('### GSE148822 NeuN-enriched bulk RNAseq');log('samples',len(ad),'AD',int(ad.sum()),'CTRL',int((1-ad).sum()),'OTC',int(region.sum()))
    log('MAPT counts AD mean',counts.iloc[j,ad==1].mean(),'CTRL mean',counts.iloc[j,ad==0].mean());log(row.to_string(index=False))

# ---------- GSE254742 ----------
def run_gse254742():
    counts=pd.read_excel('/app/data/raw/GSE254742_raw_counts.xlsx').set_index('Entrez Gene ID')
    # columns generic 1..12. GEO sample order: replicate 1 doses 0,10,25,50,75,100; replicate 2 same. Confirm through PCA loadings/order. 
    L=np.log2(counts.values.astype(float)+1)
    # Filter count depth / low genes
    keep=counts.max(axis=1)>=10;L=L[keep];G=counts.index[keep]
    # sample library size and PCA
    lib=counts.sum(0).values;log('### GSE254742 sildenafil dose RNAseq');log('genes',len(G),'samples',counts.shape[1],'library sizes',lib.tolist())
    # layout as per GEO sample sheet: dose first then replicate (consistent with dataset titles)
    dose=np.tile(np.array([0,10,25,50,75,100],float),2);rep=np.repeat([0,1],6)
    # regression log2(count+1) ~ replicate + dose. HC3 robust. Also Poisson/NB log link offset library.
    X=np.column_stack([np.ones(12),rep,dose])
    B=np.linalg.lstsq(X,L.T,rcond=None)[0];resid=L.T-X@B;df=12-X.shape[1];sigma=np.sqrt((resid**2).sum(0)/df);se=sigma*np.sqrt(np.linalg.inv(X.T@X)[2,2]);t=B[2]/se;p=2*stats.t.sf(abs(t),df);q=bh(p)
    out=pd.DataFrame({'entrez':G,'dose_beta_log2_per_uM':B[2],'t':t,'p':p,'fdr':q}).sort_values('p');out.to_csv(OUT+'/GSE254742_sildenafil_dose_response.csv',index=False)
    j=list(G).index(4137);log('MAPT log2 count',L[j].round(3).tolist());log('MAPT beta per uM',B[2,j],'t',t[j],'p',p[j],'fdr',q[j]);log('rank',list(out.entrez).index(4137)+1,'of',len(out),'n FDR<.05',int((q<0.05).sum()))
    # leave-dose-out correlations? Within-gene rank correlation with dose across reps and block permutation. Analyze per-dose means.
    M=np.array([L[:,np.where((dose==d)&(rep==r))[0][0]] for r in [0,1] for d in []])
    log('MAPT dose means',pd.DataFrame({'dose':[0,10,25,50,75,100],'mean_log2':[L[j,dose==d].mean() for d in [0,10,25,50,75,100]],'delta_vs_DMSO':[L[j,dose==d].mean()-L[j,dose==0].mean() for d in [0,10,25,50,75,100]]}).to_string(index=False))
    # positive control: PDE5A? sildenafil target gene expression, cGMP genes. report
    for gid in [8654,2983,2984,2987,3767,2986,5159,4137]:
        if gid in G:
            k=list(G).index(gid);log('gene',gid,'beta',B[2,k],'t',t[k],'p',p[k],'fdr',q[k])
    # MAPT vs gene correlations across samples
    r_all=((L-L.mean(1,keepdims=True))*(L[j]-L[j].mean())).sum(1)/np.sqrt(((L-L.mean(1,keepdims=True))**2).sum(1)*((L[j]-L[j].mean())**2).sum())
    # avoid div zero
    top=np.argsort(-np.nan_to_num(r_all))[:20]
    log('Top genes correlated with MAPT across 12 dose samples');log([(int(G[i]),round(float(r_all[i]),3)) for i in top])

# ---------- GSE300610 ----------
def run_gse300610():
    f='/tmp/GSE300610.soft.gz'; m=[]
    with gzip.open(f,'rt',errors='replace') as h:
        cur={}
        for l in h:
            if l.startswith('^SAMPLE'):
                if cur:m.append(cur)
                cur={'gsm':l.split('=',1)[1].strip()}
            elif l.startswith('!Sample_title'):cur['title']=l.split('=',1)[1].strip()
            elif l.startswith('!Sample_characteristics_ch1'):
                z=l.split('=',1)[1].strip()
                if ': ' in z:k,v=z.split(': ',1);cur[k]=v
            elif l.startswith('!platform_table_begin'):break
    m=pd.DataFrame(m);m.to_csv(OUT+'/GSE300610_samples.csv',index=False)
    # just describe perturbation design; actual TPM download was prone network. Could download 23MB if needed.
    log('### GSE300610 sample design');log(m.groupby(['cell line','genotype','treatment']).size().to_string())

if __name__=='__main__':
    try:run_gse132903()
    except Exception as e:log('ERROR GSE132903',repr(e))
    try:run_gse106241()
    except Exception as e:log('ERROR GSE106241',repr(e))
    try:run_gse226901()
    except Exception as e:log('ERROR GSE226901',repr(e))
    try:run_gse148822()
    except Exception as e:log('ERROR GSE148822',repr(e))
    try:run_gse254742()
    except Exception as e:log('ERROR GSE254742',repr(e))
    try:run_gse300610()
    except Exception as e:log('ERROR GSE300610',repr(e))
