import requests,concurrent.futures,json
p='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mavacamten/'
queries={
'pubchem':p+'property/MolecularFormula,InChIKey/JSON',
'rcsbname': 'https://search.rcsb.org/rcsbsearch/v2/query',
'clinvar':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=MYH7%5Bgene%5D%20AND%20%22hypertrophic%20cardiomyopathy%22%5Bdisease%2Fphenotype%5D&retmode=json',
'datadryad':'https://datadryad.org/api/v2/search?q=mavacamten',
'zenodo':'https://zenodo.org/api/records?q=mavacamten&size=10',
'biostudies':'https://www.ebi.ac.uk/biostudies/api/v1/search?query=mavacamten',
'coding':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/MYH7?content-type=application/json',
'clinvarvcf':'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz',
'ensemblseq':'https://rest.ensembl.org/xrefs/symbol/homo_sapiens/MYH7?object_type=gene&content-type=application/json',
'gnomadapi':'https://gnomad.broadinstitute.org/api'}
def go(it):
 k,u=it
 try:
  params={}
  if k=='rcsbname': params={'json':json.dumps({'query':{'type':'terminal','service':'text','parameters':{'attribute':'chem_comp.name','operator':'contains_words','value':'mavacamten'}},'return_type':'mol_definition'})}
  r=requests.get(u,params=params,timeout=15,stream=k=='clinvarvcf'); print(k,r.status_code,r.headers.get('Content-Length'),r.text[:3500] if k not in ('clinvarvcf','gnomadapi','datadryad','zenodo','biostudies') else (r.json().get('hits',{}).get('total',r.json().get('totalHits',None)) if k in ('datadryad','zenodo','biostudies') and r.ok and isinstance(r.json().get('hits',{}),dict) else ''))
 except Exception as e: print(k,repr(e))
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(go,queries.items()))
