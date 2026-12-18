import json,pathlib,collections
out=pathlib.Path('/app/analysis');records={}
for gene in ['SERPING1','KLKB1']:
 combined={}
 for p in pathlib.Path('/app/data').glob('clinvar_'+gene+'_summary_*.json'):
  combined.update(json.loads(p.read_text())['result'])
 combined.pop('uids',None)
 rows=[]
 for uid,d in combined.items():
  classification=d.get('germline_classification',{})
  traits=classification.get('trait_set',[])
  var=d.get('variation_set',[{}])[0]
  row={'gene':gene,'uid':uid,'accession':d['accession_version'],'name':var.get('variation_name') or d['title'],
       'title':d['title'],'variant_type':var.get('variant_type'),
       'classification':classification.get('description',''),'review':classification.get('review_status',''),
       'last_evaluated':classification.get('last_evaluated',''),
       'traits':sorted(set(x['trait_name'] for x in traits)),
       'rcv':d.get('supporting_submissions',{}).get('rcv',[]),
       'chr':((var.get('variation_loc') or [{}])[0]).get('chr',''),'canonical_spdi':var.get('canonical_spdi','')}
  rows.append(row)
 records[gene]=rows
 print('\n###',gene,'records',len(rows))
 print('Classifications',collections.Counter(x['classification'] for x in rows))
 hae=[x for x in rows if any('angioedema' in t.lower() for t in x['traits'])]
 print('HAE-labeled records',len(hae),'P/LP',sum(x['classification'] in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'] for x in hae))
 print('Non-HAE traits across all records:',sorted(set(t for x in rows for t in x['traits'] if 'angioedema' not in t.lower())))
 print('Top HAE classifications',collections.Counter(x['classification'] for x in hae))
 for x in hae[:5]:print(json.dumps(x))
 with out.joinpath('clinvar_'+gene+'.tsv').open('w') as f:
  cols=['gene','accession','name','variant_type','classification','review','last_evaluated','traits','rcv','canonical_spdi']
  f.write('\t'.join(cols)+'\n')
  for x in rows:f.write('\t'.join(';'.join(x[c]) if isinstance(x[c],list) else x[c] for c in cols).replace('\n',' ')+'\n')
# explicit control: no HAE-labeled P/LP among KLKB1
print('\nKLKB1_non_HAE_examples')
for x in records['KLKB1']:
 if x['classification'] in ['Pathogenic','Likely pathogenic']:
  print(json.dumps(x))
