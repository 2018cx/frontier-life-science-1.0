#!/usr/bin/env python3
"""Summarize evidentiary support for PA endonuclease essentiality from independent public annotations and structural conservation."""
import json,collections,glob,gzip,re
# UniProt functional annotation counts from the full downloaded search? Use separately fetched reviewed data from earlier? Re-fetch compactly from saved files where available.
# For the 176 full-length reviewed entries in uniprot_pa_*_all, count whether protein name identifies polymerase acidic.
A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json')); B=json.load(open('/app/analysis/data/uniprot_pa_B_all.json'))
def full(r):
 s=r['Sequence']; return len(s)>=650 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY') and s.count('X')<=1 and 'PA-X' not in r['Protein names'] and 'PAX' not in r['Entry Name']
for lab,rs in [('A',A),('B',B)]:
 fullr=[r for r in rs if full(r)]; rev=[r for r in fullr if r['Reviewed']=='reviewed']
 print(lab,'full_length_records',len(fullr),'unique',len({r['Sequence'] for r in fullr}),'reviewed_full',len(rev),'unique_reviewed',len({r['Sequence'] for r in rev}))
 print(' reviewed_titles',collections.Counter(r['Protein names'].split(' (EC')[0][:80] for r in rev).most_common(8))
