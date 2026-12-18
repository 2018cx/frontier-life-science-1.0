#!/usr/bin/env python3
from pathlib import Path
import json,pandas as pd,collections,numpy as np
root=Path('/app')
allvariants=[]
for release in ['gnomad_r4','gnomad_r3']:
 g=json.loads((root/f'data/raw/gnomad/PKLR_{release}.json').read_text())['data']['gene']
 print(release,'gene',g['gene_id'],g['canonical_transcript_id'],'variants',len(g['variants']),'constraint',g['gnomad_constraint'])
 rows=[]
 for x in g['variants']:
  seq=x.get('exome') or x.get('genome') or x.get('joint')
  if seq is None:continue
  row={'release':release,'variant_id':x['variant_id'],'hgvsc':x['hgvsc'],'hgvsp':x['hgvsp'],'consequence':x['consequence'],'transcript':x['transcript_id'],'source':'exome' if x.get('exome') else ('genome' if x.get('genome') else 'joint'),'AC':seq['ac'],'AN':seq['an'],'AF':seq['af'],'homozygotes':seq['homozygote_count'],'populations':json.dumps(seq['populations'],separators=(',',':')),'rsids':';'.join(x['rsids']),'flags':json.dumps(x['flags'])}
  rows.append(row);allvariants.append(row)
 print('variants with frequency records',len(rows),'with AC>0',sum(r['AC']>0 for r in rows),'with homozygotes',sum(r['homozygotes']>0 for r in rows))
 print('consequence counts',collections.Counter(r['consequence'] for r in rows))
 print('homozygote consequences',collections.Counter(r['consequence'] for r in rows if r['homozygotes']>0))
 top=[r for r in rows if r['hgvsp'] and ('missense' in r['consequence'] or 'stop' in r['consequence'] or 'frameshift' in r['consequence'])]
 for r in sorted(top,key=lambda x:x['AF'],reverse=True)[:15]:print('TOP_NON_SYN',r['hgvsp'],r['variant_id'],r['AC'],r['AN'],r['AF'],r['homozygotes'])
 for aa in ['p.Arg486Trp','p.Arg510Gln','p.Arg479His','p.Thr384Met']:
  for r in rows:
   if r['hgvsp']==aa:print('WELL_KNOWN',aa,r['AC'],r['AN'],r['AF'],r['homozygotes'])
pd.DataFrame(allvariants).to_csv(root/'analysis/tables/gnomad_PKLR_variants.tsv',sep='\t',index=False)
