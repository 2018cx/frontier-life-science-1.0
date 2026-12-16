import subprocess,json,urllib.parse,collections,re
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(u):
 return subprocess.check_output(['curl','-sS','--max-time','60','--resolve','eutils.ncbi.nlm.nih.gov:443:130.14.29.110',u])
out={}
for gene in ['ATP4A','ATP4B']:
 u=base+'esearch.fcgi?db=clinvar&term='+urllib.parse.quote(gene+'[gene]')+'&retmax=500&retmode=json'
 ids=json.loads(get(u))['esearchresult']['idlist']; rows=[]
 for i in range(0,len(ids),100):
  u=base+'esummary.fcgi?db=clinvar&id='+','.join(ids[i:i+100])+'&retmode=json'
  j=json.loads(get(u))['result']
  for k in j['uids']:
   x=j[k]; c=x.get('germline_classification',{}); traits=[t.get('trait_name','') for t in c.get('trait_set',[])]
   rows.append({'uid':k,'title':x.get('title'),'classification':c.get('description',''),'traits':traits,'review':c.get('review_status',''),'protein_change':x.get('protein_change','')})
 path=[r for r in rows if r['classification'] in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic')]
 terms=collections.Counter()
 for r in rows:
  for t in r['traits']:
   for term in ['gastric','hypomagnes','hypochlor','reflux','ulcer','magnesium','acid']:
    if term in t.lower(): terms[term]+=1
 out[gene]={'n_records':len(rows),'classification_counts':dict(collections.Counter(r['classification'] for r in rows)), 'trait_term_counts':dict(terms), 'pathogenic_records':path}
json.dump(out,open('/app/analysis/clinvar_results.json','w'),indent=2)
print(json.dumps({k:{kk:vv for kk,vv in v.items() if kk!='pathogenic_records'} for k,v in out.items()},indent=2))
for g,v in out.items():
 print('\n',g,'pathogenic n',len(v['pathogenic_records']))
 for r in v['pathogenic_records'][:20]:print(r['title'],r['traits'])
