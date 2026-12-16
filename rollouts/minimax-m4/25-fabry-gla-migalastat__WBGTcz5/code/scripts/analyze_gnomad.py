#!/usr/bin/env python3
import json, pandas as pd
p='/app/analysis/raw/gnomad_gla_mane_variants.json'
d=json.load(open(p))['data']['transcript']
rows=[]
for v in d['variants']:
    tc=v['transcript_consequence'] or {}
    ex=v.get('exome') or {}; ge=v.get('genome') or {}
    rows.append(dict(variant_id=v['variant_id'],pos=v['pos'],ref=v['ref'],alt=v['alt'],
        consequence=tc.get('major_consequence'),hgvsc=tc.get('hgvsc'),hgvsp=tc.get('hgvsp'),
        lof=tc.get('lof'),lof_filter=tc.get('lof_filter'),lof_flags=tc.get('lof_flags'),
        exome_ac=ex.get('ac'),exome_an=ex.get('an'),exome_af=ex.get('af'),exome_filters=';'.join(ex.get('filters') or []),exome_hemi=ex.get('hemizygote_count'),
        genome_ac=ge.get('ac'),genome_an=ge.get('an'),genome_af=ge.get('af'),genome_filters=';'.join(ge.get('filters') or []),genome_hemi=ge.get('hemizygote_count')))
df=pd.DataFrame(rows)
df.to_csv('/app/analysis/results/gnomad_gla_mane_variants.tsv',sep='\t',index=False)
print('variants',len(df))
print(df.consequence.value_counts().to_string())
lof_terms={'frameshift_variant','stop_gained','splice_acceptor_variant','splice_donor_variant'}
x=df[df.consequence.isin(lof_terms)]
print('\nall pLoF records',len(x),'unique',x.variant_id.nunique())
print('pLoF exome pass',((x.exome_filters=='') & x.exome_ac.notna()).sum())
print('pLoF exome pass with AC>0',((x.exome_filters=='') & (x.exome_ac.fillna(0)>0)).sum())
print('pLoF any exome AC>0', (x.exome_ac.fillna(0)>0).sum())
print('pLoF exome hemizygotes >0', (x.exome_hemi.fillna(0)>0).sum())
print('\npLoF detail')
print(x[['variant_id','consequence','hgvsc','hgvsp','lof','lof_filter','lof_flags','exome_ac','exome_an','exome_af','exome_filters','exome_hemi','genome_ac','genome_filters','genome_hemi']].to_string(index=False))
