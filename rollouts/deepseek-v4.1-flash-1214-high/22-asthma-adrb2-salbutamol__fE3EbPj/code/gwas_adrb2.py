import gzip, json, numpy as np, math
# The exonic file's columns are OR, CI_lower, CI_upper, p, EAF, SE, beta; beta is explicitly NA.
windows={'ADRB2':('5',148826611,148828623),'ADRB1':('10',114043866,114046904)}
out={}
with gzip.open('/app/analysis/data/GCST90081461_build38.tsv.gz','rt') as h:
 hdr=h.readline().rstrip('\n').split('\t'); idx={k:i for i,k in enumerate(hdr)}
 data=[l.rstrip('\n').split('\t') for l in h]
for g,(chrom,s,e) in windows.items():
 rows=[]
 for a in data:
  if a[idx['chromosome']] not in (chrom,'chr'+chrom) or not a[idx['base_pair_location']].isdigit(): continue
  p=int(a[idx['base_pair_location']])
  if s<=p<=e:
   try:
    OR=float(a[idx['odds_ratio']]); se=float(a[idx['standard_error']]); pv=float(a[idx['p_value']]); eaf=float(a[idx['effect_allele_frequency']])
   except: continue
   beta=math.log(OR)
   rows.append({'pos':p,'log_OR':beta,'se':se,'p':pv,'OR':OR,'ea':a[idx['effect_allele']],'oa':a[idx['other_allele']],'eaf':eaf})
 if rows:
  ps=np.array([r['p'] for r in rows]); out[g]={'n':len(rows),'min_p':float(ps.min()),'lead':min(rows,key=lambda r:r['p']),'n_p_lt_0.05':int((ps<.05).sum()),'n_p_lt_1e-4':int((ps<1e-4).sum()),'allele_freq_median':float(np.median([r['eaf'] for r in rows]))}
 else: out[g]={'n':0}
print(json.dumps(out,indent=2)); json.dump(out,open('/app/analysis/output/gwas_adrb2_exonic.json','w'),indent=2)
