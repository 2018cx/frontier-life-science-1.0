"""Explicit alt-allele MR estimates and approximate Bayesian colocalization in IL4R region."""
from pathlib import Path
import json
import duckdb
import numpy as np
import pandas as pd
import pysam
import requests
from scipy.stats import norm

ROOT=Path('/app')
FG='https://storage.googleapis.com/finngen-public-data-r11/summary_stats/finngen_R11_J10_ASTHMA_EXMORE.gz'
COLS=['chromosome','position','ref','alt','rsid_gwas','nearest','p_gwas','mlogp','beta_gwas','se_gwas','af_controls','af_cases','af_pooled']
GENES={'ENSG00000155666':'KDM8','ENSG00000169189':'NSMCE1','ENSG00000077238':'IL4R','ENSG00000103522':'IL21R','ENSG00000077235':'GTF3C1'}
EXPOSURES=[
 ('INTERVAL_RNA whole blood','QTS000053','QTD001000',4729),
 ('GTEx v10 whole blood','QTS000015','QTD000356',800),
 ('GTEx v10 lung whole blood','QTS000015','QTD000271',601),
 ('OneK1K CD4 TCM','QTS000048','QTD000891',997),
]


def eqtl_fetch(study,dataset,name):
    out=ROOT/f'data/raw/{dataset}_cis.tsv'
    if out.exists():return pd.read_csv(out,sep='\t')
    url=f'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/{study}/{dataset}/{dataset}.all.parquet'
    db=duckdb.connect()
    db.execute('INSTALL httpfs;LOAD httpfs;')
    print('REMOTE EQTL',url,flush=True)
    df=db.execute(f'''SELECT chromosome,position,ref,alt,variant,rsid,molecular_trait_id,
                       beta,se,pvalue,maf,ma_samples FROM read_parquet('{url}')
                  WHERE chromosome='16' AND position BETWEEN 26600000 AND 28600000
                  AND molecular_trait_id IN {tuple(GENES)}''').df()
    df=df.drop_duplicates(['variant','molecular_trait_id'])
    df.to_csv(out,sep='\t',index=False)
    print('FETCHED',name,len(df),df.groupby('molecular_trait_id').size().to_dict(),flush=True)
    return df


def abf(beta,se,variance):
    se=np.asarray(se,dtype=float);beta=np.asarray(beta,dtype=float)
    v=se**2
    r=np.sqrt(v/(v+variance))
    return np.log(r)+variance*beta**2/(2*v*(v+variance))


def coloc(eqtl,gwas):
    n=len(eqtl)
    l1=abf(eqtl.beta.values,eqtl.se.values,0.15)
    l2=abf(eqtl.beta_gwas.values,eqtl.se_gwas.values,0.30)
    scores=np.array([0,
      np.log(1e-4)+np.log(np.sum(np.exp(l1))),
      np.log(1e-4)+np.log(np.sum(np.exp(l2))),
      np.log(1e-5)+np.log(np.sum(np.exp(l1+l2)))])
    pp=np.exp(scores-np.max(scores));pp/=pp.sum()
    return {'n':n,'PP0':pp[0],'PP1_eqtl_only':pp[1],'PP2_gwas_only':pp[2],
            'PP3_one_shared_variant':pp[3],'dominant_shared_variant':eqtl.iloc[np.argmax(l1+l2)].variant,
            'sum_pvalue1':sum(eqtl.pvalue<1e-4),'sum_pvalue2':sum(eqtl.p_gwas<1e-4)}


def wald(beta_e,se_e,beta_y,se_y):
    ratio=beta_y/beta_e
    delta=np.sqrt((se_y/beta_e)**2+(beta_y*se_e/beta_e**2)**2)
    return {'expression_change_beta':beta_e,'expression_change_se':se_e,'asthma_logOR':beta_y,
            'asthma_logOR_se':se_y,'MR_logOR_per_norm_expression':ratio,
            'MR_logOR_lo95':ratio-1.96*delta,'MR_logOR_hi95':ratio+1.96*delta,
            'asthma_OR_per_norm_expression':np.exp(ratio),'asthma_OR_lo95':np.exp(ratio-1.96*delta),'asthma_OR_hi95':np.exp(ratio+1.96*delta)}


# Use a full finite 2-Mb region. Header supplied directly to pysam to avoid blessed prefix parsing.
fgpath=ROOT/'data/intermediate/finggene_asthma_chr16_26.6-28.6.tsv'
if not fgpath.exists():
    with pysam.TabixFile(FG) as remote:rows=[x.split('\t') for x in remote.fetch('16',26_600_000,28_600_000)]
    assert all(len(x)==13 for x in rows)
    pd.DataFrame(rows,columns=COLS).to_csv(fgpath,sep='\t',index=False)
fg=pd.read_csv(fgpath,sep='\t',dtype={'chromosome':str,'ref':str,'alt':str})
z=fg.beta_gwas/fg.se_gwas
err=dict(value='global p rounding',max_abs_logp=np.max(np.abs(np.log10(2*norm.sf(np.abs(z)))-np.log10(fg.p_gwas))))
# Only if f.p_gwas is finite: strict check printed derived P column should agree with mlogp.
for row_z,row_p,row_mlogp in zip(z,fg.p_gwas,fg.mlogp):
    if row_p>0:assert abs(-np.log10(row_p)-row_mlogp)<0.002,(row_p,row_mlogp)
print('FG VALIDATION: two-sided -log10(P) agrees with FinnGen mlogp to 0.002 for nonzero printed P',flush=True)
try:
    meta=requests.get('https://r11.finngen.fi/api/pheno/J10_ASTHMA_EXMORE',timeout=30).json()
    print('FG META',meta['phenostring'],meta['num_cases'],meta['num_controls'],flush=True)
    (ROOT/'data/raw/finngen_endpoint_only.json').write_text(json.dumps({k:meta[k] for k in ['phenocode','phenostring','num_cases','num_controls']},indent=2))
except Exception as ex:print('Metadata endpoint optional error',ex,flush=True)

summary=[];all_wald=[]
base=fg[(fg.position>=27260000)&(fg.position<=27380000)].copy()
for name,study,dataset,n in EXPOSURES:
    e=eqtl_fetch(study,dataset,name)
    e['chromosome']='16'
    for gene_id,gene in GENES.items():
        subset=e[e.molecular_trait_id==gene_id]
        merged=subset.merge(fg,on=['chromosome','position','ref','alt'])
        if len(merged)==0:
            print('NO DATA',name,gene,flush=True);continue
        assert not merged[['variant','position','ref','alt']].duplicated().any(), 'must use biallelic exact ref/alt keys'
        merged.to_csv(ROOT/f'data/intermediate/{dataset}_{gene}_exact_matched.tsv',sep='\t',index=False)
        for scope,x in [('binomial_EUR_and_Finn',merged),('IL4R_25kb_per_side',merged[(merged.position>=27313668-25000)&(merged.position<=27364778+25000)])]:
            if len(x)==0:continue
            c=coloc(x,x);c.update({'dataset':name,'gene':gene,'scope':scope,'n_samples':n})
            summary.append(c)
            print('COLOC',name,gene,scope,c,flush=True)
        if gene=='IL4R':
            y=merged[['rsid','variant','position','beta','se','pvalue','beta_gwas','se_gwas','p_gwas']].copy()
            strong=y[np.abs(y.beta/y.se)>5.29].copy()
            rows=[{'rsid':rr.rsid,'variant':rr.variant,'position':rr.position,
                   'eqtl_P':rr.pvalue,'asthma_P':rr.p_gwas,
                   **wald(rr.beta,rr.se,rr.beta_gwas,rr.se_gwas)} for rr in strong.itertuples()]
            all_wald.extend([{'dataset':name,**r} for r in rows])
            for r in rows:print('WALD',name,r,flush=True)
            print('OBSERVED ASTHMA LEAD IN WHOLE REGION',fg.nlargest(1,'mlogp').iloc[0].to_dict())

# Differential colocalization among distinct nearby genes prevents calling locus-specific PP3 IL4R alone.
pd.DataFrame(summary).to_csv(ROOT/'data/intermediate/coloc_summary.tsv',sep='\t',index=False)
pd.DataFrame(all_wald).to_csv(ROOT/'data/intermediate/single_snp_wald.tsv',sep='\t',index=False)
print('RESULT COUNT',len(summary),'WALD',len(all_wald),flush=True)
