import requests,concurrent.futures,json
from pathlib import Path
p=Path('/app/data/raw')
urls={'itc':'https://api.figshare.com/v2/articles/29078407','chem':'https://files.rcsb.org/ligands/download/2AL.cif','pubchem':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/tafamidis/property/CID,MolecularFormula,InChIKey/JSON','uniprot':'https://rest.uniprot.org/uniprotkb/P02766.fasta','pan_docs':'https://pan.ukbb.broadinstitute.org/docs/per-phenotype-files','gwascatalog':'https://www.ebi.ac.uk/gwas/rest/api/efoTraits/search/findByEfoTrait?trait=amyloidosis','clinvar':'https://www.ncbi.nlm.nih.gov/clinvar/variation/13426/?report=xml','pan_manifest':'https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz','ukbppp':'https://registry.opendata.aws/ukbppp/'}
for id in '3tct 6e6z 6e72 6e74 6e77 6fft 8aww 8yqd 9s94 9s95 4his 1tta 1ttb 1ttc 1ttr 4pwe 8ade 8pke 8pkf 8pkg 9bdm 9bdr 7ob4 6sdz 8tdn 8tdo 8e7i 8e7e 8e7j 8e7h 8e7d'.split():
 urls[id+'.cif']=f'https://files.rcsb.org/download/{id.upper()}.cif'
for i,term in enumerate(['fibril','wild-type','cardiomyopathy','V122I','V30M','T119M']):
 urls[f'query{i}']='https://www.ebi.ac.uk/pdbe/search/pdb/select?rows=300&fl=pdb_id,title,resolution,emdb_accession&q=title:*'+term+'*'
def run(x):
 k,u=x
 try:
  r=requests.get(u,timeout=30);print(k,r.status_code,len(r.content));r.raise_for_status();(p/k).write_bytes(r.content)
  if k=='itc':print(k,[(f['name'],f['downloadUrl'],f['size']) for f in r.json()['files']]);
  if k=='pubchem':print(k,r.text)
  if k.startswith('query'):print(k,[(x['pdb_id'],x['title'],x.get('emdb_accession')) for x in r.json()['response']['docs'] if any(s in x['title'].lower() for s in ('transthyretin','v122i','t119m'))]);
 except Exception as e:print(k,e)
with concurrent.futures.ThreadPoolExecutor(max_workers=14) as e:list(e.map(run,urls.items()))
