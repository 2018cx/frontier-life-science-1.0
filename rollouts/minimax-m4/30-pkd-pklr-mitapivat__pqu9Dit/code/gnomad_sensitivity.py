#!/usr/bin/env python3
"""Dataset-size sensitivity query.  Only r4 exposes joint homozygote fields in
the response used here; missing fields are reported as missing, not as zero.
If the API is rate-limited, use the previously downloaded raw JSON."""
import requests,netutil,json,os,time
netutil.install(); u='https://gnomad.broadinstitute.org/api'
q='''query Gene($gene_id:String!,$reference_genome:ReferenceGenomeId!,$dataset:DatasetId!){gene(gene_id:$gene_id,reference_genome:$reference_genome){symbol gnomad_constraint{exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper pli} variants(dataset:$dataset){variant_id consequence lof joint{ac an homozygote_count}}}}'''
for ds in ['gnomad_r4','gnomad_r4_non_ukb','gnomad_r3']:
 d=None; source='api'
 try:
  r=requests.post(u,json={'query':q,'variables':{'gene_id':'ENSG00000143627','reference_genome':'GRCh38','dataset':ds}},timeout=600)
  if r.status_code==200: d=r.json()['data']['gene']
  else: source=f'cached (API status {r.status_code})'
 except Exception as e:
  source=f'cached (API exception {type(e).__name__})'
 if d is None:
  p=f'/app/data/raw/gnomad_pkLR_{ds}.json'
  if not os.path.exists(p):
   print(ds,'UNAVAILABLE',source); continue
  d=json.load(open(p))
 V=d['variants']; hc=[v for v in V if v.get('lof')=='HC']
 with_joint=[v for v in hc if v.get('joint') is not None]
 hom=sum((v.get('joint') or {}).get('homozygote_count',0)>0 for v in with_joint)
 print(ds,'source',source,'variants',len(V),'hc_lof',len(hc),'hc_with_joint_fields',len(with_joint),'hc_homozygous_among_reported_joint',hom if with_joint else 'NA','constraint',d['gnomad_constraint'])
