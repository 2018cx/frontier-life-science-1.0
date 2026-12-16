import gzip,re,json,math
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

def parse_series(path):
    meta={}; m={}
    with gzip.open(path,'rt',errors='replace') as f:
        chars=[]
        for line in f:
            if line.startswith('!Sample_characteristics_ch1'):
                chars.append([x.strip('"') for x in line.rstrip().split('\t')[1:]])
            elif line.startswith('!Sample_title'):
                m['title']=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
            elif line.startswith('!Sample_geo_accession'):
                m['gsm']=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
    n=len(m['title']); rows=[]
    for i in range(n):
        d={'title':m['title'][i],'gsm':m['gsm'][i]}
        for arr in chars:
            k,v=arr[i].split(':',1); d[k.strip()]=v.strip()
        rows.append(d)
    return pd.DataFrame(rows)

def analyze_gse58434():
    meta=parse_series('/app/data/geo/GSE58434_series_matrix.txt.gz')
    fp=pd.read_csv('/app/data/geo/GSE58434_All_Sample_FPKM_Matrix.txt.gz',sep='\t',low_memory=False)
    smpc=[c for c in fp if c.startswith('S-')]
    mm=meta.set_index('title').loc[smpc].reset_index()
    counts=pd.crosstab(mm['disease'],mm['treatment']).to_dict()
    # Each unique sample should have donor and treatment; paired analysis uses donor key.
    use=fp[['gene_short_name']+smpc].copy()
    # collapse duplicate gene symbols by sum FPKM
    use=use.groupby('gene_short_name')[smpc].sum()
    log=np.log2(use+1)
    base=mm[mm.treatment=='Baseline'][['title','donor','disease']]
    alb=mm[mm.treatment=='Albuterol'][['title','donor','disease']]
    pairs=base.merge(alb,on=['donor','disease'],suffixes=('_base','_alb'))
    # differential paired t-test on 17 donors
    B=log[pairs.title_base].to_numpy(); A=log[pairs.title_alb].to_numpy()
    delta=A-B
    t,p=stats.ttest_rel(A,B,axis=1); p=np.where(np.isfinite(p),p,1)
    q=multipletests(p,method='fdr_bh')[1]
    diff=pd.DataFrame({'gene':log.index,'base_mean_log2':B.mean(1),'alb_mean_log2':A.mean(1),'delta_mean_log2':delta.mean(1),'median_delta':np.median(delta,axis=1),'t':t,'p':p,'q':q,'n_up_gt0':(delta>0).sum(1),'n_down_lt0':(delta<0).sum(1)})
    diff=diff.sort_values('p')
    # expression ranks; restrict to protein-coding-ish entries with nonempty gene and >0 in >=75% samples
    expr=use[use.max(axis=1)>0]
    med=expr.median(axis=1); mean=expr.mean(axis=1)
    rank_med=med.rank(method='min',ascending=False)
    genes=['ADRB2','ADRB1','ADRB3','ACTA2','MYH11','TAGLN','CNN1','SLC26A4','PLN','CREB1','ADCY5','ADCY6','GPRC5A','PDE3A','PDE4D','ADRBK1','ARRB2','DUSP1','KLF15','NR4A1']
    ex={}
    for g in genes:
        if g in use.index:
            r=use.loc[g]
            ex[g]={'median_FPKM':float(r.median()),'mean_FPKM':float(r.mean()),'min_FPKM':float(r.min()),'max_FPKM':float(r.max()),'median_rank':int(rank_med[g]),'rank_n':int(expr.shape[0]),'baseline_median_asthma':float(use.loc[g,base[base.disease=='Asthma'].title].median()),'baseline_median_control':float(use.loc[g,base[base.disease=='Control'].title].median()),'albuterol_delta_log2':float(diff.set_index('gene').loc[g,'delta_mean_log2']),'albuterol_p':float(diff.set_index('gene').loc[g,'p']),'albuterol_q':float(diff.set_index('gene').loc[g,'q'])}
    # baseline disease contrast (independent at baseline) and albuterol deltas by disease
    bl_A=log[base[base.disease=='Asthma'].title]; bl_C=log[base[base.disease=='Control'].title]
    bt,bp=stats.ttest_ind(bl_A,bl_C,axis=1,equal_var=False)
    disease=pd.DataFrame({'gene':log.index,'asthma_minus_control':bl_A.mean(1).to_numpy()-bl_C.mean(1).to_numpy(),'p':bp})
    # paired delta separately by group
    grp={}
    for dis in ['Asthma','Control']:
        pp=pairs[pairs.disease==dis]
        dd=log[pp.title_alb].to_numpy()-log[pp.title_base].to_numpy()
        tt,ppv=stats.ttest_rel(log[pp.title_alb].to_numpy(),log[pp.title_base].to_numpy(),axis=1)
        grp[dis]={'n':len(pp),'ADRB2_delta_log2':float(dd[log.index.get_loc('ADRB2')].mean()),'ADRB2_p':float(ppv[log.index.get_loc('ADRB2')]),'top_up':log.index[np.argsort(tt)[-10:][::-1]].tolist(),'top_down':log.index[np.argsort(tt)[:10]].tolist()}
    return {'sample_counts':{f'{k[0]}_{k[1]}':v for k,v in counts.items()},'matrix_samples':len(smpc),'paired_donors':len(pairs),'pairs_by_disease':pairs.disease.value_counts().to_dict(),'expression':ex,'top_albuterol':diff.head(30).to_dict('records'),'baseline_disease_top':disease.sort_values('p').head(20).to_dict('records'),'group_specific':grp}

def analyze_gse52778():
    meta=parse_series('/app/data/geo/GSE52778_series_matrix.txt.gz')
    fp=pd.read_csv('/app/data/geo/GSE52778_All_Sample_FPKM_Matrix.txt.gz',sep=r'\s+',low_memory=False)
    use=fp[['gene_short_name']+[c for c in fp if c.startswith(('Alb_LL','Untreated_LL','Dex_LL','Alb_Dex_LL'))]]
    use=use.groupby('gene_short_name')[use.columns[1:]].sum()
    log=np.log2(use+1)
    def c2(a,b):
        A=log[[c for c in log if c.startswith(a+'_LL')]].to_numpy(); B=log[[c for c in log if c.startswith(b+'_LL')]].to_numpy()
        tt,p=stats.ttest_ind(A,B,axis=1,equal_var=False)
        return pd.DataFrame({'gene':log.index,'delta':A.mean(1)-B.mean(1),'t':tt,'p':p})
    alb=c2('Alb','Untreated'); dex=c2('Dex','Untreated'); combo=c2('Alb_Dex','Untreated')
    genes=['ADRB2','ADRB1','ADRB3','ACTA2','MYH11','TAGLN','DUSP1','KLF15','NR4A1','PDE3A','PDE4D','ADRBK1','ARRB2']
    # rank genes
    med=use.median(axis=1); rank=med.rank(method='min',ascending=False); n=int((use.max(axis=1)>0).sum())
    ex={g:{'median_FPKM':float(use.loc[g].median()),'min':float(use.loc[g].min()),'max':float(use.loc[g].max()),'rank':int(rank[g]),'rank_n':n,'alb_delta':float(alb.set_index('gene').loc[g,'delta']),'alb_p':float(alb.set_index('gene').loc[g,'p'])} for g in genes if g in use.index}
    # list all groups' sample columns
    return {'meta_treatments':meta.treatment.value_counts().to_dict(),'n_columns_by_group':{g:len([c for c in log if c.startswith(g+'_LL')]) for g in ['Alb','Untreated','Dex','Alb_Dex']},'expression':ex,'top_albuterol':alb.sort_values('p').head(20).to_dict('records')}

out={'GSE58434':analyze_gse58434(),'GSE52778':analyze_gse52778()}
open('/app/data/asm_analysis.json','w').write(json.dumps(out,indent=2))
print(json.dumps(out,indent=2)[:20000])
