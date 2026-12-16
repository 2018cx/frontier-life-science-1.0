from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests,json
from urllib.parse import quote
queries={
 'rcsbchem':'https://search.rcsb.org/rcsbsearch/v2/query?json='+quote(json.dumps({'query':{'type':'terminal','service':'chemical','parameters':{'value':'XAYGBKHKBBXDAK-UHFFFAOYSA-N','type':'descriptor','descriptor_type':'InChIKey','match_type':'graph-exact'}},'return_type':'mol_definition'})),
 'rcsbpk':'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P30613',
 'pkm':'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P14618',
 'clinvar':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&id=15973,15974,15975,15976,15977,15978,15979,15980,5007857&rettype=vcv&retmode=xml',
 'ctgov':'https://clinicaltrials.gov/api/v2/studies/NCT02476916',
 'patents':'https://patents.google.com/xhr/query?url=q%3D%2522AG-348%2522%2B%2522EC50%2522&exp=',
 'chem6eo':'https://data.rcsb.org/rest/v1/core/chemcomp/6EO',
 'fda':'https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/216196Orig1s000MultidisciplineR.pdf',
}
def get(t):
 k,u=t
 try:
  r=requests.get(u,timeout=22); print(k,r.status_code,len(r.content));
  if r.ok: Path('data',k).write_bytes(r.content)
 except Exception as e: print(k,e)
with ThreadPoolExecutor() as e: list(e.map(get,queries.items()))
for k in ('rcsbchem','rcsbpk','pkm','chem6eo','patents'):
 p=Path('data',k)
 if p.exists():
  d=json.loads(p.read_text())
  if k in ('rcsbpk','pkm'): d=sorted(set(i['pdb_id'] for i in next(iter(d.values()))))
  if k=='chem6eo': d=d.get('rcsb_chem_comp_descriptor')
  if k=='patents': d=[x.get('patent',{}).get('publication_number') for x in d['results']['cluster'][0]['result']]
  print(k,d)
