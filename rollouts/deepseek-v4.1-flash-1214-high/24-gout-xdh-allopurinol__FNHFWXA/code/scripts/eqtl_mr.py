import pandas as pd, numpy as np, glob, os, re, gzip
from scipy.stats import chi2, norm
OUT='/app/analysis/out'

# Parse GTEx XDH independent rows
rows=[]
for line in open(f'{OUT}/gtex_XDH_independent.tsv'):
    fn,rest=line.rstrip().split(':',1)
    tissue=os.path.basename(fn).replace('.v8.independent_eqtls.txt.gz','')
    x=rest.split('\t')
    cols=['gene_id','num_var','beta_shape1','beta_shape2','true_df','pval_true_df','variant_id','tss_distance','minor_allele_samples','minor_allele_count','maf','ref_factor','pval_nominal','slope','slope_se','pval_perm','pval_beta','rank']
    d=dict(zip(cols,x)); d['tissue']=tissue
    m=re.match(r'chr(\d+)_(\d+)_([^_]+)_([^_]+)_b38',d['variant_id'])
    d['chrom'],d['pos'],d['ref'],d['alt']=m.groups();d['pos']=int(d['pos'])
    for k in ['slope','slope_se','pval_nominal']:d[k]=float(d[k])
    rows.append(d)
g=pd.DataFrame(rows)

gout=pd.read_csv(f'{OUT}/gout_XDH_locus.tsv',sep='\t'); gout.columns=['chrom','pos','ref','alt','rsid','nearest','p','mlogp','beta','se','af','af_cases','af_controls']
gs=pd.read_csv(f'{OUT}/gout_strict_XDH_locus.tsv',sep='\t'); gs.columns=gout.columns
urate=pd.read_csv(f'{OUT}/urate_XDH_locus.tsv',sep='\t').rename(columns={'base_pair_location':'pos'})

def lookup(gwas,pos,a1,a2,effect_col,other_col,beta_col,se_col,p_col):
    q=gwas[(gwas['pos']==pos)&(((gwas[effect_col]==a1)&(gwas[other_col]==a2))|((gwas[effect_col]==a2)&(gwas[other_col]==a1)))]
    if q.empty:return None
    r=q.iloc[0]; sign=1 if r[effect_col]==a1 else -1
    return {'beta':sign*float(r[beta_col]),'se':float(r[se_col]),'p':float(r[p_col]),'rsid':str(r.get('rsid',''))}

def ivw(items):
    # item = (exposure beta, exposure se, outcome beta, outcome se)
    est=[]; se=[]
    for be,see,bo,seo in items:
        est.append(bo/be); se.append(seo/abs(be))
    w=1/np.array(se)**2; b=float(np.sum(w*np.array(est))/np.sum(w)); fixed_se=float(np.sqrt(1/np.sum(w)))
    if len(est)==1:return b,fixed_se,None,None
    Q=float(np.sum(w*(np.array(est)-b)**2)); df=len(est)-1
    tau2=max(0,float((Q-df)/(np.sum(w)-np.sum(w*w)/np.sum(w))))
    re_se=float(np.sqrt(1/np.sum(w)+tau2))
    return b,re_se,Q,float(chi2.sf(Q,df))

detail=[]; tissue=[]
for (t,be,see),grp in g.groupby(['tissue','slope','slope_se']):
    pass
for tissue_name,grp in g.groupby('tissue'):
    items={'gout':[],'gout_strict':[],'urate':[]}
    for _,r in grp.iterrows():
        for oname,obj in [('gout',gout),('gout_strict',gs)]:
            hit=lookup(obj,r.pos,r.alt,r.ref,'alt','ref','beta','se','p')
            if hit:
                items[oname].append((r.slope,r.slope_se,hit['beta'],hit['se']))
                detail.append({'tissue':tissue_name,'variant':r.variant_id,'rsid':hit['rsid'],'eqtl_beta':r.slope,'eqtl_se':r.slope_se,'eqtl_p':r.pval_nominal,'outcome':oname,'out_beta':hit['beta'],'out_se':hit['se'],'out_p':hit['p'],'wald':hit['beta']/r.slope})
        hit=lookup(urate,r.pos,r.alt,r.ref,'effect_allele','other_allele','beta','standard_error','p_value')
        if hit:
            items['urate'].append((r.slope,r.slope_se,hit['beta'],hit['se']))
            detail.append({'tissue':tissue_name,'variant':r.variant_id,'rsid':hit['rsid'],'eqtl_beta':r.slope,'eqtl_se':r.slope_se,'eqtl_p':r.pval_nominal,'outcome':'urate','out_beta':hit['beta'],'out_se':hit['se'],'out_p':hit['p'],'wald':hit['beta']/r.slope})
    for oname,it in items.items():
        if not it:continue
        b,se,Q,phet=ivw(it)
        tissue.append({'tissue':tissue_name,'outcome':oname,'n_instruments':len(it),'beta_per_expr_sd':b,'se':se,'p':2*norm.sf(abs(b/se)),'Q':Q,'p_het':phet})
pd.DataFrame(detail).to_csv(f'{OUT}/eqtl_mr_detail.tsv',sep='\t',index=False)
res=pd.DataFrame(tissue);res.to_csv(f'{OUT}/eqtl_mr_by_tissue.tsv',sep='\t',index=False)

print('GTEx independent XDH variants:',len(g),'tissues:',g.tissue.nunique())
print(g[['tissue','variant_id','slope','slope_se','pval_nominal']].to_string(index=False))
print('\nMatched MR results by tissue:')
print(res.to_string(index=False))
for oname in ['gout','gout_strict','urate']:
    d=pd.DataFrame(detail);d=d[d.outcome==oname]
    print('\n',oname,'matched rows',len(d),'unique variants',d.variant.nunique(),
          'direction+',sum(d.wald>0),'direction-',sum(d.wald<0),
          'outcome p<.05',sum(d.out_p<.05),'outcome p<.05e-8',sum(d.out_p<5e-8))
    print(d[['tissue','variant','rsid','eqtl_beta','out_beta','out_se','out_p','wald']].to_string(index=False))
