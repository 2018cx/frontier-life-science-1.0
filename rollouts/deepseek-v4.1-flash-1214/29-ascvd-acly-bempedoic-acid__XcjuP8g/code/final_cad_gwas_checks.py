import json,gzip,math,statistics
# exact known eQTL loci and closest CAD candidates by position to evaluate broad locus systematically
m=json.load(open('/app/data/raw/gtex_acly_eqtl_rsid_grch37pos.json'))
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json'))
# CAD 40.0-40.9M rows
cad=[]
with gzip.open('/app/data/raw/gwas/GCST90081466.tsv.gz','rt') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t')))
  if d.get('chromosome')=='17' and 39_900_000<=int(d['base_pair_location'])<=41_000_000: cad.append(d)
# nearest CAD within 5kb for eQTL lead SNPs in each tissue (proxy as not exact LD)
for tissue in ['Artery_Tibial','Artery_Coronary','Thyroid']:
 leads=sorted([x for x in eq if x['tissueSiteDetailId']==tissue],key=lambda z:z['pValue'])[:5]
 print('\n',tissue)
 for x in leads:
  rs=x['snpId']; p=m.get(rs); near=[]
  if p:
   near=[d for d in cad if abs(int(d['base_pair_location'])-p)<=5000]
   near.sort(key=lambda d:abs(int(d['base_pair_location'])-p))
  print(rs,p,x['pValue'],'near',[(d['base_pair_location'],d['odds_ratio'],d['p_value'],int(d['base_pair_location'])-p) for d in near[:2]])
