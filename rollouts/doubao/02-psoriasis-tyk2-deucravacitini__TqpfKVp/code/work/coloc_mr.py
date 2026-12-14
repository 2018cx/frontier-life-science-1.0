import pandas as pd, numpy as np, json, sys
sys.path.insert(0,'work')
from coloc_lib import coloc
fg=pd.read_csv('data/gwas/finngen_R12_L12_PSORIASIS_tyk2_region.tsv',sep='\t')
fg=fg.dropna(subset=['rsids']).copy(); fg=fg[~fg.rsids.str.contains(';')]
fg=fg.rename(columns={'rsids':'rsid','beta':'g_beta','sebeta':'g_se','pval':'g_p','ref':'g_ref','alt':'g_alt'})[['rsid','g_ref','g_alt','g_beta','g_se','g_p','af_alt']]
results={}
for t in ('blood','spleen','skin_sun'):
    eq=pd.read_csv(f'data/eqtl/gtexv10_{t}_TYK2.tsv',sep='\t').dropna(subset=['rsid']).copy()
    eq=eq.sort_values('pvalue').drop_duplicates('rsid')
    eq=eq.rename(columns={'beta':'e_beta','se':'e_se','pvalue':'e_p'})[['rsid','ref','alt','e_beta','e_se','e_p','maf','ma_samples']]
    m=fg.merge(eq,on='rsid',how='inner').dropna()
    concord=(m.g_ref==m.ref)&(m.g_alt==m.alt)
    m=m[(m.g_se>0)&(m.e_se>0)&concord]
    res=coloc(m[['g_beta','g_se']].rename(columns={'g_beta':'beta','g_se':'se'}),
              m[['e_beta','e_se']].rename(columns={'e_beta':'beta','e_se':'se'}))
    lead=m.nsmallest(1,'e_p').iloc[0]
    ratio=lead.g_beta/lead.e_beta
    se_ratio=abs(ratio)*np.sqrt((lead.g_se/lead.g_beta)**2+(lead.e_se/lead.e_beta)**2)
    func={}
    for rs in ('rs34536443','rs12720356','rs2304256'):
        h=m[m.rsid==rs]
        if len(h):
            h=h.iloc[0]; r=h.g_beta/h.e_beta
            sr=abs(r)*np.sqrt((h.g_se/h.g_beta)**2+(h.e_se/h.e_beta)**2)
            func[rs]=dict(g_beta=round(h.g_beta,4),g_p=float(h.g_p),e_beta=round(h.e_beta,4),
                          e_p=float(h.e_p),wald_ratio=round(r,3),wald_se=round(sr,3),F=round((h.e_beta/h.e_se)**2,1))
    results[t]=dict(coloc=res,n_shared=len(m),allele_concordant=int(concord.sum()),total_merged=len(fg.merge(eq,on='rsid')),
                    lead=dict(rsid=lead.rsid,g_p=float(lead.g_p),e_p=float(lead.e_p),g_beta=float(lead.g_beta),
                              e_beta=float(lead.e_beta),wald_ratio=round(ratio,3),wald_se=round(se_ratio,3),
                              F=round((lead.e_beta/lead.e_se)**2,1)),functional=func)
print(json.dumps(results,indent=1))
json.dump(results,open('work/coloc_mr_results.json','w'),indent=1)
