import requests,json
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
term='GLA[gene] AND pathogenic[clinical significance]'
r=requests.get(base+'esearch.fcgi',params={'db':'clinvar','term':term,'retmode':'json','retmax':10000});r.raise_for_status();ids=r.json()['esearchresult']['idlist'];print('search records',len(ids))
all=[]
for i in range(0,len(ids),30):
 rr=requests.get(base+'esummary.fcgi',params={'db':'clinvar','id':','.join(ids[i:i+30]),'retmode':'json'}); data=rr.json()
 if 'result' not in data: continue
 j=data['result']
 for uid in j['uids']:
  x=j[uid]; genes=[g.get('symbol') for g in x.get('genes',[])]; cls=x.get('germline_classification',{}).get('description','')
  if 'GLA' not in genes or cls not in ('Pathogenic','Likely pathogenic'):continue
  for v in x.get('variation_set',[]):
   all.append({'accession':x.get('accession'),'class':cls,'review':x.get('germline_classification',{}).get('review_status'),'name':v.get('variation_name'),'type':v.get('variant_type')})
print('variant records',len(all),'variant types',{})
from collections import Counter
print(Counter(x['type'] for x in all));
for x in all:
 if x['type']=='single nucleotide variant' and 'p.' in (x['name'] or ''):print(x)
open('analysis/clinvar_pathogenic.json','w').write(json.dumps(all,indent=2))
