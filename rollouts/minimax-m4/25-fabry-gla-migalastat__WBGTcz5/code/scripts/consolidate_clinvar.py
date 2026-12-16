#!/usr/bin/env python3
import json, glob, re, os
import pandas as pd
records={}
for p in sorted(glob.glob('/app/analysis/raw/clinvar_esummary/batch_*.json')):
    try:
        d=json.load(open(p))['result']
    except Exception:
        continue
    for uid in d['uids']:
        r=d[uid]
        v=r.get('variation_set') or []
        v0=v[0] if v else {}
        locs=v0.get('variation_loc') or []
        cur=next((x for x in locs if x.get('status')=='current' and x.get('assembly_name')=='GRCh38'), {})
        gc=r.get('germline_classification') or {}
        traits=gc.get('trait_set') or []
        genes=r.get('genes') or []
        records[uid]={
            'uid':uid,
            'accession':r.get('accession_version'),
            'title':r.get('title'),
            'obj_type':r.get('obj_type'),
            'variant_type':v0.get('variant_type'),
            'canonical_spdi':v0.get('canonical_spdi'),
            'cdna_change':v0.get('cdna_change'),
            'protein_change':r.get('protein_change'),
            'molecular_consequences':';'.join(r.get('molecular_consequence_list') or []),
            'germline_classification':gc.get('description'),
            'review_status':gc.get('review_status'),
            'last_evaluated':gc.get('last_evaluated'),
            'traits':';'.join(sorted({t.get('trait_name','') for t in traits})),
            'genes':';'.join(sorted({g.get('symbol','') for g in genes})),
            'gla_gene':any(g.get('symbol')=='GLA' for g in genes),
            'chr':cur.get('chr'),'start':cur.get('start'),'stop':cur.get('stop'),
            'ref':cur.get('ref'),'alt':cur.get('alt'),
            'n_scv':len((r.get('supporting_submissions') or {}).get('scv') or []),
            'n_rcv':len((r.get('supporting_submissions') or {}).get('rcv') or []),
            'allele_frequencies':json.dumps(v0.get('allele_freq_set') or []),
        }
df=pd.DataFrame.from_dict(records,orient='index')
df.to_csv('/app/analysis/results/clinvar_gla_records.tsv',sep='\t',index=False)
print('records',len(df),'unique accessions',df.accession.nunique(),'GLA records',df.gla_gene.sum())
print('\nclassification')
print(df.germline_classification.fillna('MISSING').value_counts().to_string())
print('\nreview status')
print(df.review_status.fillna('MISSING').value_counts().to_string())
print('\nobject type')
print(df.obj_type.fillna('MISSING').value_counts().to_string())
print('\nFabry trait records',df.traits.str.contains('Fabry',case=False,na=False).sum())
print('P/LP',df.germline_classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']).sum())
print('P/LP with Fabry trait',(df.germline_classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']) & df.traits.str.contains('Fabry',case=False,na=False)).sum())
