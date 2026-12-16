import requests,re,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
urls={
 'drugs_fda':'https://api.fda.gov/drug/drugsfda.json?search=products.brand_name:PYRUKYND',
 'fda_toc':'https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/216196Orig1s000TOC.cfm',
 'fda_integrated':'https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/216196Orig1s000IntegratedR.pdf',
 'protein':'https://rest.uniprot.org/uniprotkb/P30613.fasta?includeIsoform=true',
 'drug':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/property/MolecularFormula,InChIKey,SMILES/JSON',
 'patent_search':'https://patents.google.com/xhr/query?url=q%3D%2522pyruvate%2Bkinase%2522%2Bq%3D%2522cyclopropylmethyl%2522%2Bbefore%3Dpriority%3A20190101%26num%3D30&exp=',
 'rcsb_name':'https://www.ebi.ac.uk/pdbe/search/pdb/select?q=compound_name:mitapivat&rows=100&fl=pdb_id,compound_id,compound_name&wt=json',
 'trial_placebo':'https://clinicaltrials.gov/api/v2/studies/NCT03548220',
}
def get(t):
 k,u=t
 try:
  r=requests.get(u,timeout=22);print(k,r.status_code,len(r.content));
  if r.ok:
   Path('data',k).write_bytes(r.content)
   if k=='drugs_fda':
    j=r.json()['results'][0];print(j['application_number'],[(s['submission_number'],s.get('application_docs')) for s in j['submissions'] if s['submission_type']=='ORIG'])
   if k=='fda_toc': print(re.findall(r'href="([^"]+216196[^"]+)"',r.text))
   if k=='rcsb_name': print(r.json()['response'])
   if k=='patent_search': print([d.get('patent',{}).get('publication_number') for cl in r.json()['results']['cluster'] for d in cl['result']])
 except Exception as e: print(k,e)
with ThreadPoolExecutor() as e: list(e.map(get,urls.items()))
