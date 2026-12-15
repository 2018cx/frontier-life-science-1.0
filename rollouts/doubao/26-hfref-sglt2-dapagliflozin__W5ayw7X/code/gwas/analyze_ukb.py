import pandas as pd, numpy as np
from scipy import stats
genes={"SLC5A2":{"chr":16,"start":31494323,"end":31502181},
       "SLC5A1":{"chr":22,"start":32439019,"end":32509016}}
for f,label in [("GCST007714_NICM_loci.tsv","NICM (nonischemic cardiomyopathy, HFrEF-like, 1816 cases / 390k)")]:
    df=pd.read_csv(f, sep="\t"); df=df[df['p.value'].notna()]
    print("="*72); print(label)
    for g,loc in genes.items():
        d=df[df.chr==loc['chr']]
        body=d[(d.pos>=loc['start'])&(d.pos<=loc['end'])]
        cis=d[(d.pos>=loc['start']-250000)&(d.pos<=loc['end']+250000)]
        for name,x in [("gene body",body),("cis ±250kb",cis)]:
            i=x['p.value'].idxmin(); r=x.loc[i]
            print(f"  {g} {name:11s} n={len(x):4d} minP={r['p.value']:.3e} at {int(r.pos)} beta={r.beta:.4f} ({r.MarkerName}); P<5e-8: {int((x['p.value']<5e-8).sum())}; median P={x['p.value'].median():.3f}")
    chi=np.median((df.beta/ (df.beta/ stats.norm.ppf(df['p.value']/2).clip(-1e9,1e9)*0+1))*0+ (stats.norm.ppf(df['p.value']/2))**2) if False else None
    z=df.beta/np.abs(df.beta/stats.norm.ppf(df['p.value']/2).clip(-1e9,1e9))
    print("  median chi2 (background):", round(float(np.median(z**2)),3), "lambda:", round(float(np.median(z**2)/stats.chi2.ppf(.5,1)),3))
