from regions import genes
import pandas as pd,numpy as np,json
for g in ['CALCA','CALCRL','RAMP1','CALCR','TRPM8','PHACTR1']:
 d=pd.read_table(g+'.tsv',dtype={'#chrom':str});c=d['#chrom'][0];s,e=genes[g,c];d=d[d.af_alt.between(.01,.99)].sort_values('pval');print(g)
 for w in [0,50000,500000]:
  t=d[d.pos.between(s-w,e+w)];r=t.iloc[0];print(w,len(t),r.pos,r.rsids,r.ref,r.alt,r.nearest_genes,r.pval,r.beta,r.sebeta,np.exp(r.beta+np.array([-1.96,0,1.96])*r.sebeta).round(4),min(1,r.pval*len(t)))
 if g in ('CALCA','CALCRL'):print([a for (a,b),(x,y) in genes.items() if b==c and x<=e+50000 and y>=s-50000])
j=json.load(open('trial'));p=j['protocolSection'];print(p['designModule']['designInfo'],p['eligibilityModule']['eligibilityCriteria'][:750]);o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'];print([a['title'] for a in o[:4]])
for a in o[:2]:print(a['denoms'],a['classes'][0]['categories'][0]['measurements'])
