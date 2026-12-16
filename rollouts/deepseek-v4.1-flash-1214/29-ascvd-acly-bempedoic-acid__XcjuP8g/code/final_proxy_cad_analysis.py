import sys,json,gzip,math,requests
sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
vv=json.load(open('/app/data/raw/ensembl_grch38_acly_variations.json'))
bypos={}
for v in vv:
 if v.get('feature_type')=='variation':
  bypos.setdefault(v.get('start'),[]).append(v)
# CAD rows in region, mapping to rs IDs using exact position + alleles
p='/app/data/raw/gwas/GCST90081466.tsv.gz'; cad=[]
with gzip.open(p,'rt') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t')))
  if d.get('chromosome')=='17' and 41850000<=int(d['base_pair_location'])<=41950000: cad.append(d)
rs_to_cad={}
for d in cad:
 pos=int(d['base_pair_location']); al={d['other_allele'],d['effect_allele']}
 for v in bypos.get(pos,[]):
  if al.issubset(set(v.get('alleles',[]))): rs_to_cad[v['id']]=d
print('CAD rows',len(cad),'rs mapped',len(rs_to_cad))
ld=json.load(open('/app/data/raw/ensembl_ld_acly_grch38_r2_0.5.json'))
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json'))
for tissue in ['Artery_Tibial','Thyroid','Artery_Coronary']:
 eqt=sorted([x for x in eq if x['tissueSiteDetailId']==tissue],key=lambda z:z['pValue'])
 print('\nTISSUE',tissue,'n',len(eqt))
 tested=0
 for x in eqt[:30]:
  rs=x['snpId']; prox=[]
  for z in ld:
   if z['variation1']==rs or z['variation2']==rs:
    o=z['variation2'] if z['variation1']==rs else z['variation1']
    if o in rs_to_cad: prox.append((float(z['r2']),o,rs_to_cad[o]))
  if prox:
   tested+=1; print('lead',rs,x['pValue'],x['nes'],'proxies',sorted([(r,o,d['odds_ratio'],d['p_value'],d['base_pair_location']) for r,o,d in prox],reverse=True)[:3])
 print('leads with CAD proxy',tested)
