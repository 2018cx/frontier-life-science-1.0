"""Causality-relevant variant/registration annotation, reviewed not pedigree reanalysis."""
import pathlib,json,csv,collections
out=pathlib.Path('/app/analysis')
# exact 'Pathogenic' 'Likely pathogenic' 'Pathogenic/Likely pathogenic' only, P/LP interpreted as labels.
rows=[]
for p in pathlib.Path('/app/data').glob('clinvar_SERPING1_summary_[0-9]*.json'):
 for uid,d in json.load(open(p))['result'].items():
  if uid=='uids':continue
  c=d.get('germline_classification',{});traits=[x['trait_name'] for x in c.get('trait_set',[])]
  if any('angioedema' in t.lower() for t in traits) and c['description'] in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']:
   row={'accession':d['accession_version'],'title':d['title'],'classification':c['description'],'traits':';'.join(traits)}
   rows.append(row)
print('clinvar HAE specific pathogenic/informative rows counts',len(rows))
# Coordinates are 2026 Deity date, not genome variants historic discovery date. External clinical assertions not experimental causality
for gene in ['SERPING1','KLKB1']:
 records=json.load(open('/app/data/' + ('P05155' if gene=='SERPING1' else 'P03952') + '.json'))
 if gene=='KLKB1':
  print('KLKB1 uniprot disease annotation:')
  for c in records['comments']:
   if c['commentType']=='DISEASE':print(c['disease']['diseaseId'],c['disease'].get('note'))
# direct primary prekallikrein LOF traits; no HAE
rows=list(csv.DictReader(open(out/'clinvar_KLKB1.tsv'),delimiter='\t'))
pre=[x for x in rows if 'prekallikrein' in x['traits'].lower() and 'Pathogenic' in x['classification']]
for x in pre:
 if any(w in x['name'].lower() for w in ['fs','ter','del']):print('PERTURBATION variant association',x['accession'],x['name'],x['classification'],x['traits'])
print('KLKB1 functional loss allele clinically associated with blood clotting cascade deficiency not HAE; records above not recomputed pedigrees.')
