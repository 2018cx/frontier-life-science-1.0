import numpy as np,pandas as pd,math
from scipy.stats import norm
# GTEx IL4R cis associations, effect allele is ALT (col4)
g=pd.read_csv('/app/analysis/gtex_blood_il4r.tsv',sep='\t',header=None)
g.columns=['gene','chr','pos','ref','alt','vid','ac_minor','maf','p','beta','se','type','ac','an','x','gene2','mol','q','rsid']
# FinnGen asthma, effect allele ALT col3
f=pd.read_csv('/app/analysis/finngen_asthma_il4r_locus.tsv',sep='\t',header=None,names=['chr','pos','ref','alt','rsids','gene','p','mlogp','beta','se','af','af_cases','af_controls'])
x=g[g.rsid=='rs6498011'].iloc[0];y=f[f.pos==x.pos]
assert len(y)==1;y=y.iloc[0]
assert x.ref==y.ref and x.alt==y.alt,(x.ref,x.alt,y.ref,y.alt)
bx,sx=x.beta,x.se;by,sy=y.beta,y.se
b=by/bx;se=math.sqrt(sy**2/bx**2+by**2*sx**2/bx**4);z=b/se;p=2*norm.sf(abs(z))
freq=x.ac/x.an;r2exp=2*bx**2*freq*(1-freq);F=(bx/sx)**2
print('instrument',x.rsid,x.ref,x.alt,'eQTL beta/se/p',bx,sx,x.p,'outcome beta/se/p',by,sy,y.p)
print('allele_freq',freq,'F',F,'R2_expression',r2exp)
print('Wald beta',b,'se',se,'95CI',b-1.96*se,b+1.96*se,'OR',math.exp(b),'OR95',math.exp(b-1.96*se),math.exp(b+1.96*se),'p',p)
# counts from manifest
cases,controls=59100,259839
print('samples',cases+controls,'cases',cases,'controls',controls,'case_fraction',cases/(cases+controls))
