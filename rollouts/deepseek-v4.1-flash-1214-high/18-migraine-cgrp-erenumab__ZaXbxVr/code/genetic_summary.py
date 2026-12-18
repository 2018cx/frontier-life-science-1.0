import pandas as pd, numpy as np, json
from scipy.stats import norm, chi2
# Study-specific summary rows. All effects are for the G allele at rs1496162.
meta=pd.read_csv('/app/analysis/gwas/GCST90000016_regions.tsv.gz',sep='\t')
regular=pd.read_csv('/app/analysis/gwas/finngen_regions.tsv.gz',sep='\t')
trip=pd.read_csv('/app/analysis/gwas/finngen_triptan_rs1496162.tsv',sep='\t',header=None,
    names=['chrom','pos','ref','alt','rsid','nearest_genes','p','mlogp','beta','se','af','afcase','afcontrol'])
# Locus summaries use gene-body +/-500 kb.
windows={'CALCA':('11',14466622,15022357),'CALCRL':('2',186843129,187948460),'RAMP1':('2',237358893,238412114)}
out={'locus_summaries':{},'rs1496162':{}}
for gene,(c,s,e) in windows.items():
    if gene=='RAMP1':
        d=pd.read_csv('/app/analysis/gwas/GCST90000016_RAMP1.tsv.gz',sep='\t')
        out['locus_summaries'][gene]={'GCST90000016_meta':{'n':len(d),'gws':int((d.p<5e-8).sum()),'min_p':float(d.p.min())}}
        continue
    for name,d in [('GCST90000016_meta',meta),('FinnGen_R12_G6',regular)]:
        x=d[(d.locus==gene)&(d.pos>=s)&(d.pos<=e)]
        t=x.loc[x.p.idxmin()]
        out['locus_summaries'].setdefault(gene,{})[name]={'n':len(x),'gws':int((x.p<5e-8).sum()),'min_p':float(t.p),
             'top_rsid':str(t.rsid),'top_pos':int(t.pos),'beta':float(t.beta),'se':float(t.se)}
m=meta[(meta.locus=='CALCA')&(meta.rsid=='rs1496162')].iloc[0]
f=regular[(regular.locus=='CALCA')&(regular.rsid=='rs1496162')].iloc[0]
t=trip.iloc[0]
for name,row in [('GCST90000016_meta',m),('FinnGen_R12_G6',f),('FinnGen_R12_TRIPTAN',t)]:
    out['rs1496162'][name]={'beta':float(row.beta),'se':float(row.se),'p':float(row.p),'or':float(np.exp(row.beta)),
                            'ref':str(row.ref),'alt':str(row.alt)}
# Fixed-effect inverse-variance meta-analysis of the large meta-GWAS and the independent
# FinnGen triptan endpoint. The two FinnGen endpoints share participants, so only one is used.
rows=[m,t]; w=np.array([1/x.se**2 for x in rows]); b=np.array([x.beta for x in rows])
pooled=(w*b).sum()/w.sum(); se=1/np.sqrt(w.sum()); z=pooled/se
Q=(w*(b-pooled)**2).sum(); Qp=chi2.sf(Q,len(rows)-1)
out['independent_meta_rs1496162']={'beta':float(pooled),'se':float(se),'z':float(z),'p':float(2*norm.sf(abs(z))),
    'or':float(np.exp(pooled)),'Q':float(Q),'heterogeneity_p':float(Qp)}
json.dump(out,open('/app/analysis/genetic_summary.json','w'),indent=2)
print(json.dumps(out,indent=2))
