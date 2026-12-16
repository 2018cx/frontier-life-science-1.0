import sys,json,gzip,math,requests; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Map GRCh37 CAD rows to rsIDs using Ensembl variation overlap response
vv=json.load(open('/app/data/raw/ensembl_grch37_acly_variations.json'))
print('vars',len(vv),vv[0])
bypos={}
for v in vv:
 if v.get('feature_type')!='variation':continue
 p=v.get('start'); al=set(v.get('alleles',[]));
 if p not in bypos: bypos[p]=[]
 bypos[p].append((v['id'],al,v.get('minor_allele'),v.get('MAF')))
cad=[]
with gzip.open('/app/data/raw/gwas/GCST90081466.tsv.gz','rt') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t')))
  try:c=int(d['chromosome']);p=int(d['base_pair_location'])
  except:continue
  if c==17 and 40020000<=p<=40090000: cad.append(d)
mapped={}
for d in cad:
 p=int(d['base_pair_location']); alleles={d['other_allele'],d['effect_allele']}
 for rs,al,*_ in bypos.get(p,[]):
  if alleles.issubset(al): mapped[rs]=d
print('cad rows',len(cad),'mapped',len(mapped))
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json')); eqt=[x for x in eq if x['tissueSiteDetailId']=='Artery_Tibial']
leads=sorted(eqt,key=lambda z:z['pValue'])[:30]
ld=json.load(open('/app/data/raw/ensembl_ld_acly_grch37_r2_0.8.json'))
for x in leads[:15]:
 rs=x['snpId']; prox=[]
 for z in ld:
  if z['variation1']==rs or z['variation2']==rs:
   other=z['variation2'] if z['variation1']==rs else z['variation1']
   if other in mapped: prox.append((float(z['r2']),other,mapped[other]))
 print('lead',rs,x['pValue'],x['nes'],'nproxy',len(prox))
 for r2,o,d in sorted(prox,reverse=True)[:5]: print(' ',r2,o,d['odds_ratio'],d['p_value'],d['effect_allele'])
