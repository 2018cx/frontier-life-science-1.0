import pathlib,json,csv
out=pathlib.Path('/app/analysis');summary=[];hae=[]
for gene in ['SERPING1','KLKB1','F12','PLG','F11']:
 res={};total=json.load(open(pathlib.Path('/app/data')/f'clinvar_{gene}_allids.json')) if (pathlib.Path('/app/data')/f'clinvar_{gene}_allids.json').exists() else json.load(open(pathlib.Path('/app/data')/f'clinvar_{gene}_search.json'))['esearchresult']['idlist']
 for p in pathlib.Path('/app/data').glob(f'clinvar_{gene}_summary_[0-9]*.json'):
  if not p.stat().st_size or not p.read_text().startswith('{'):continue
  data=json.load(open(p))['result'];res.update({uid:d for uid,d in data.items() if uid!='uids'})
 hnum=0;pnum=0;traits=set()
 for uid,d in res.items():
  c=d.get('germline_classification',{});tr=c.get('trait_set',[])
  if any('angioedema' in x['trait_name'].lower() for x in tr):
   hnum+=1;traits.update(x['trait_name'] for x in tr)
   if c['description'] in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']:pnum+=1
   hae.append({'gene':gene,'accession':d['accession_version'],'classification':c['description'],'review_status':c.get('review_status',''),'traits':','.join(x['trait_name'] for x in tr),'title':d['title']})
 summary.append({'gene':gene,'source_expected_uid_count':len(total),'downloaded_unique_records':len(res),'HAE_labeled_records':hnum,'Pathogenic_Likely_pathogenic_HAE':pnum,'HAE_trait_names':';'.join(sorted(traits)),'fully_downloaded':len(res)==len(total)})
 print(summary[-1])
with (out/'clinvar_HAE_comparison.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=summary[0].keys(),delimiter='\t');w.writeheader();w.writerows(summary)
with (out/'clinvar_related_HAE_detail.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=hae[0].keys(),delimiter='\t');w.writeheader();w.writerows(hae)
for gene in ['F11']:
 ids=total
 if len(res)<len(ids):print('F11 missing',len(ids)-len(res),'do not conclude categorical F11 absence')
