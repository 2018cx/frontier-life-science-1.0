#!/usr/bin/env python3
import csv,json,glob,os,math
out={}
for p in glob.glob('/app/data/raw/gwas_windows/GCST90654628_*'):
 rows=[]
 for l in open(p):
  x=l.rstrip().split('\t');rows.append({'pos':int(x[1]),'effect_allele':x[2],'other_allele':x[3],'beta':float(x[4]),'se':float(x[5]),'eaf':float(x[6]),'p':float(x[7]),'rsid':x[8]})
 out[os.path.basename(p)]={'n':len(rows),'min_p':min(r['p'] for r in rows) if rows else None,'median_beta':__import__('statistics').median(r['beta'] for r in rows) if rows else None,'rows':rows}
 print(os.path.basename(p),'n',len(rows),'min_p',out[os.path.basename(p)]['min_p'],'median_beta',out[os.path.basename(p)]['median_beta'])
json.dump(out,open('/app/analysis/tables/gwas_hfref_slc5a2_region.json','w'),indent=2)
