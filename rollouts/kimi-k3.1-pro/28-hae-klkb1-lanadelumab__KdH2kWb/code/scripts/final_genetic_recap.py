import json,pathlib,collections,csv
out=pathlib.Path('/app/analysis')
for gene in ['SERPING1','KLKB1','F12','PLG']:
 rows=[]
 for p in pathlib.Path('/app/data').glob(f'clinvar_{gene}_summary_[0-9]*.json'):
  if not p.stat().st_size or not p.read_text().startswith('{'):continue
  for uid,d in json.load(open(p))['result'].items():
   if uid=='uids':continue
   c=d.get('germline_classification',{});traits=[t['trait_name'] for t in c.get('trait_set',[])]
   if gene=='KLKB1' and c.get('description','') in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']:
    if 'prekallikrein' in ';'.join(traits).lower():rows.append((d['accession_version'],d['title'],c['description'],c.get('review_status'),traits))
 print(gene,'Path/Likely direct prekallikrein diagnoses records:',rows)
# C1 mutation loss of function categories conservative among canonical nuclear variants,
# classification raw used as association-level human genetic perturbation not experimental effect in each case.
rows=list(csv.DictReader(open('/app/analysis/clinvar_SERPING1.tsv'),delimiter='\t'))
hae=[x for x in rows if 'angioedema' in x['traits'].lower() and x['classification'] in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']]
print('Canonical HAE P/LP variant types',collections.Counter(x['variant_type'] for x in hae))
print('Review labels',collections.Counter(x['review'] for x in hae))
