import pandas as pd,pysam,json
x=pd.read_csv('/app/analysis/eqtlgen_ACLY.tsv',sep='\t')
rs=set(x.SNP)
# Non-Finnish GLGC European LDL (GRCh37, columns documented in downloaded README)
gl='https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/nonFinnish_only_LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz'
f=pysam.TabixFile(gl,index=gl+'.tbi')
cols=['rsid','chrom','pos','ref','alt','N','N_studies','alt_af','beta','se','mlogp','p','mlogp_gc','p_gc']
rows=[]
for line in f.fetch('17',39800000,41000000):
 z=line.split('\t')
 if z[0] in rs and z[5]!='NA' and z[8]!='NA' and z[9]!='NA':rows.append(z)
g=pd.DataFrame(rows,columns=cols);g.to_csv('/app/analysis/acly_glgc_ldl.tsv',sep='\t',index=False)
print('GLGC matched',len(g),'observed',g.rsid.nunique(),'N range',pd.to_numeric(g.N).min(),pd.to_numeric(g.N).max())
# FinnGen R12 outcome files (GRCh38)
for ep in ['I9_CHD','I9_MI_STRICT']:
 url=f'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{ep}.gz'
 ff=pysam.TabixFile(url,index=url+'.tbi')
 rr=[]
 for line in ff.fetch('17',41500000,42800000):
  z=line.split('\t')
  # rsids can comma-separated
  if any(q in rs for q in z[4].split(',')):rr.append(z)
 o=pd.DataFrame(rr,columns=['chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls'])
 o.to_csv(f'/app/analysis/acly_finngen_{ep}.tsv',sep='\t',index=False)
 print(ep,'rows',len(o),'unique rs tokens',len({q for v in o.rsids for q in str(v).split(',')} & rs))
