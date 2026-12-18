import pysam,csv,math,json
from scipy.stats import norm
p='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/'
cols=['chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls']
for phen in ['L12_PSORIASIS','L12_PSORI_VULG','M13_PSORIARTH']:
 t=pysam.TabixFile(p+'finngen_R12_'+phen+'.gz',parser=pysam.asTuple())
 rows=list(t.fetch('19',10352300,10352500));print('REGION',phen,len(rows))
 if rows:print('NEAREST',rows[0])
 # Single variant retrieval with ranges bracketing and strictly index filtering
 row=[x for x in t.fetch('19',10352000,10353000) if x[1]=='10352442' and x[4]=='rs34536443']
 print('P1104A',phen,row)
 if row:
  r=row[0];beta=float(r[8]);se=float(r[9]);or_=math.exp(beta);lo=math.exp(beta-1.96*se);hi=math.exp(beta+1.96*se)
  print('RESULT',phen,dict(OR=or_,lower=lo,upper=hi,z=beta/se,pval=r[6],effect_af=float(r[10]),ref=r[2],alt=r[3]))
 t.close()
# Fetch known protective candidate variant rs34536443 in two common phenotypes for replication of coding effect direction
# Collect region of independent second known missense allele I684S rs12720370
for phen in ['L12_PSORIASIS','L12_PSORI_VULG']:
 t=pysam.TabixFile(p+'finngen_R12_'+phen+'.gz',parser=pysam.asTuple())
 for rs in ['rs34536443','rs12720370','rs35018800','rs2304256','rs55882956']:
  rr=[x for x in t.fetch('19',10350000,10379999) if rs in x[4].split(',')]
  print('RS',phen,rs,rr)
 t.close()
