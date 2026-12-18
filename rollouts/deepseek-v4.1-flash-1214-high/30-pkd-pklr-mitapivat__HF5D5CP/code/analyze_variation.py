#!/usr/bin/env python3
"""Independent analysis of ClinVar PKLR records, gnomAD v4 counts, and PKLR structure.
Uses raw records as inputs and writes reproducible tables/JSON.
"""
import json, pathlib, re, math
import pandas as pd, numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import gzip
from collections import Counter, defaultdict

DATA=pathlib.Path('/app/data'); OUT=pathlib.Path('/app/analysis')
clin=json.load(open(DATA/'clinvar_pklr_esummary.json'))
rows=[]
for uid,x in clin.items():
    if uid=='uids': continue
    trait=[c.get('trait_name','') for c in x.get('germline_classification',{}).get('trait_set',[])]
    pcs=[]
    # Parse the protein change printed in the primary title, which is the NM_000298.6 RefSeq PKLR transcript.
    # (The separate protein_change field lists multiple isoforms in no consistent order.)
    m=re.search(r'p\.([A-Z][a-z]{2})(\d+)([A-Za-z]{3}|\*|[A-Za-z]{1,2})[^)]*\)', x.get('title',''))
    if m:
        aa3to1={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V','Ter':'*'}
        ref=aa3to1.get(m.group(1)); alt3=m.group(3); alt=aa3to1.get(alt3, alt3[0] if alt3=='fs' else alt3)
        if ref: pcs.append((ref,int(m.group(2)),alt))
    rows.append({'uid':uid,'title':x.get('title',''),'variant_type':x.get('obj_type',''),
                 'review_status':x.get('germline_classification',{}).get('review_status',''),
                 'classification':x.get('germline_classification',{}).get('description',''),
                 'traits':'|'.join(trait),'has_pk_deficiency':any(t.lower()=='deficiency of pyruvate kinase' for t in trait),
                 'has_pk_hyperactivity':any('hyperactivity' in t.lower() for t in trait),
                 'protein_changes':';'.join(f'{a}{n}{b}' for a,n,b in pcs),
                 'positions':';'.join(str(p[1]) for p in pcs),
                 'gene': '|'.join(g.get('symbol','') for g in x.get('genes',[]))})
df=pd.DataFrame(rows)
# Remove nothing: one row per ClinVar variation record. Summary by classification.
summary=df.groupby(['has_pk_deficiency','classification']).size().reset_index(name='n')
summary.to_csv(OUT/'clinvar_classification_summary.csv',index=False)
# Parse per-variant rows, including multi-change records
expanded=df.explode('positions')
expanded['position']=pd.to_numeric(expanded['positions'],errors='coerce')
expanded=expanded.dropna(subset=['position']).astype({'position':int})
expanded.to_csv(OUT/'clinvar_variants_parsed.csv',index=False)
# Count trait-associated records and pathogenic/likely pathogenic
for label,mask in [
 ('All PKLR ClinVar records',np.ones(len(df),dtype=bool)),
 ('Records listing Deficiency of pyruvate kinase',df.has_pk_deficiency),
 ('Records listing PK hyperactivity',df.has_pk_hyperactivity),
 ('Records listing neither',~(df.has_pk_deficiency|df.has_pk_hyperactivity)),
]:
    s=df[mask]
    plp=s.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']).sum()
    benign=s.classification.isin(['Benign','Likely benign','Benign/Likely benign']).sum()
    vus=s.classification.eq('Uncertain significance').sum()
    conflict=s.classification.eq('Conflicting classifications of pathogenicity').sum()
    print(f'{label}: n={len(s)}, P/LP={plp}, benign/likely benign={benign}, VUS={vus}, conflicting={conflict}')

# gnomAD v4 variant counts. Derive allele number total and very rare count.
g=json.load(open(DATA/'gnomad_pklr_v4.json'))['data']['gene']['variants']
grows=[]
for v in g:
    ex=v.get('exome') or {}; ge=v.get('genome') or {}
    ex_ac=ex.get('ac',0) or 0; ex_an=ex.get('an',0) or 0
    ge_ac=ge.get('ac',0) or 0; ge_an=ge.get('an',0) or 0
    ac=ex_ac+ge_ac; an=ex_an+ge_an
    grows.append({'variant_id':v['variant_id'],'rsids':';'.join(v.get('rsids',[])),
                  'exome_ac':ex_ac,'exome_an':ex_an,'genome_ac':ge_ac,'genome_an':ge_an,
                  'combined_ac':ac,'combined_an':an,'af_combined_naive': ac/an if an else np.nan})
gdf=pd.DataFrame(grows); gdf.to_csv(OUT/'gnomad_pklr_variants_summary.csv',index=False)
an_max=max(gdf.exome_an.max(),gdf.genome_an.max())
print('\ngnomAD v4 PKLR: n_variants',len(gdf),'variants with combined AC=0',int((gdf.combined_ac==0).sum()),
      'singleton combined AC=1',int((gdf.combined_ac==1).sum()),'AF<1e-4',int((gdf.af_combined_naive<1e-4).sum()),
      'max exome AN',gdf.exome_an.max(),'max genome AN',gdf.genome_an.max())

# Authoritative isoform-, structure-, and variant-level analyses are in
# analyze_activity_contacts.py and analyze_disease_link.py.
print('\nSee analyze_activity_contacts.py for corrected RefSeq isoform mapping and controls.')
