#!/usr/bin/env python3
import json,pandas as pd
ROOT='/app/analysis'
rows=[]
for g in ['KLKB1','SERPING1']:
 v=json.load(open(f'{ROOT}/gnomad_variants_{g}.json'))['data']['gene']['variants']
 hc=[x for x in v if (x.get('transcript_consequence') or {}).get('lof')=='HC']
 def passed(x):
  return any(x.get(k) is not None and not (x[k].get('filters') or []) for k in ('exome','genome'))
 p=[x for x in hc if passed(x)]
 ac_ex=sum((x.get('exome') or {}).get('ac') or 0 for x in p)
 ac_ge=sum((x.get('genome') or {}).get('ac') or 0 for x in p)
 hom=sum((x.get('exome') or {}).get('homozygote_count') or 0 for x in p)+sum((x.get('genome') or {}).get('homozygote_count') or 0 for x in p)
 top=sorted(p,key=lambda x:((x.get('exome') or {}).get('ac') or 0)+((x.get('genome') or {}).get('ac') or 0),reverse=True)[0]
 rows.append(dict(gene=g,total_variants=len(v),high_confidence_plof_variants=len(hc),pass_filter_high_confidence_plof=len(p),exome_allele_count=ac_ex,genome_allele_count=ac_ge,total_allele_count=ac_ex+ac_ge,homozygotes=hom,top_variant=top['variant_id'],top_variant_hgvsc=(top.get('transcript_consequence') or {}).get('hgvsc'),top_variant_hgvsp=(top.get('transcript_consequence') or {}).get('hgvsp'),top_variant_ac=((top.get('exome') or {}).get('ac') or 0)+((top.get('genome') or {}).get('ac') or 0),top_variant_homozygotes=((top.get('exome') or {}).get('homozygote_count') or 0)+((top.get('genome') or {}).get('homozygote_count') or 0)))
d=pd.DataFrame(rows);d.to_csv(f'{ROOT}/tables/gnomad_plof_summary.tsv',sep='\t',index=False);print(d.to_string(index=False))
c=json.load(open(f'{ROOT}/gnomad_constraint_selected.json'));r=[]
for x in c:
 if x['symbol'] in ('KLKB1','SERPING1','F11','F12','PLG','KNG1'):
  z=x['gnomad_constraint'];r.append(dict(gene=x['symbol'],obs_lof=z['obs_lof'],exp_lof=z['exp_lof'],oe_lof=z['oe_lof'],oe_lof_lower=z['oe_lof_lower'],oe_lof_upper=z['oe_lof_upper'],pli=z['pli'],lof_z=z['lof_z']))
pd.DataFrame(r).to_csv(f'{ROOT}/tables/gnomad_constraint_summary.tsv',sep='\t',index=False);print('\n',pd.DataFrame(r).to_string(index=False))
