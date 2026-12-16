import pandas as pd,numpy as np,math,json
from scipy.stats import norm
out={}
# PGC 2012/2017 meta-analysis, GRCh37
p=pd.read_csv('data/GCST005527.tsv.gz',sep='\t',low_memory=False); reg=p[(pd.to_numeric(p.chrom,errors='coerce')==19)&(p.pos>=10455000)&(p.pos<=10495000)].copy()
# GCST90019017 independent release, extracted from sorted full file, GRCh37
m=pd.read_csv('data/GCST90019017_TYK2.tsv',sep='\t').rename(columns={'base_pair_location':'pos','chromosome':'chrom','p_value':'p'});
for name,d,effect_col,beta_col,se_col in [
 ('GCST005527',reg,'effect_allele','beta','se'),
 ('GCST90019017',m,'effect_allele','beta','standard_error')]:
 v=d[d.pos==10463118].iloc[0]; beta=float(v[beta_col]); se=float(v[se_col]);z=beta/se
 rec={'effect_allele':str(v[effect_col]).upper(),'other_allele':str(v['other_allele']).upper(),'beta':beta,'se':se,'z':z,
      'odds_ratio':math.exp(beta),'ci95':[math.exp(beta-1.959964*se),math.exp(beta+1.959964*se)],'p':float(v.p_value if 'p_value' in d else v.p), 'n_variants_in_extract':len(d)}
 others=d[(d.pos!=10463118)&np.isfinite(d[beta_col])].sort_values('p_value' if 'p_value' in d else 'p')
 rec['strongest_other']=[{'pos':int(x.pos),'beta':float(x[beta_col]),'se':float(x[se_col]),'p':float(x['p_value'] if 'p_value' in d else x.p),'effect_allele':str(x[effect_col]).upper(),'distance_bp':int(x.pos-10463118)} for _,x in others.head(5).iterrows()]
 out[name]=rec
out['annotation']={'genomic_allele': 'G>C', 'coding_allele':'C>G on TYK2 reverse strand','amino_acid':'p.Pro1104Ala','domain':'kinase 2 / JH1 (897-1176)'}
print(json.dumps(out,indent=2));json.dump(out,open('results/gwas_tyk2.json','w'),indent=2)
reg.to_csv('results/GCST005527_TYK2.tsv',sep='\t',index=False)
