"""Fetch the exact inputs used in the report. Run before the analysis scripts."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv,gzip,requests
raw=Path('/app/data/raw');raw.mkdir(parents=True,exist_ok=True)
release='https://pan-ukb-us-east-1.s3.amazonaws.com/'
urls={'pan_manifest':release+'sumstats_release/phenotype_manifest.tsv.bgz',
 'grch37':'https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/XDH?content-type=application/json',
 'veplead':'https://grch37.rest.ensembl.org/vep/human/region/2:31570917-31570917:1/C?content-type=application/json'}
for local,pdb in {'pdb':'3BDJ','8j79':'8J79','3amz':'3AMZ','3nrz':'3NRZ','2e1q':'2E1Q','1n5x.cif':'1N5X'}.items():
 urls[local]=f'https://files.rcsb.org/download/{pdb}.cif'
for local,pdb in {'pdb_sf':'3BDJ','8j79_sf':'8J79'}.items():urls[local]=f'https://files.rcsb.org/download/{pdb}-sf.cif'
for pdb in ['3bdj','8j79','3amz','3nrz']:
 for suffix in ['.ccp4','_diff.ccp4']:
  urls[pdb+suffix]='https://www.ebi.ac.uk/pdbe/entry-files/'+pdb+suffix
for comp in ['141','TEI']:urls['ccd'+comp.lower()]=f'https://files.rcsb.org/ligands/download/{comp}.cif'
for local,acc in {'unifasta':'P47989','bovfasta':'P80457'}.items():urls[local]=f'https://rest.uniprot.org/uniprotkb/{acc}.fasta'
for local,name in {'pc_all':'allopurinol','pc_oxy':'oxypurinol','pc_feb':'febuxostat'}.items():urls[local]=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/SDF'
for n in ['NCT00174915','NCT00325195','NCT04772313','NCT02956278','NCT01988402','NCT01451645','NCT00175019','NCT01493531','NCT03274063']:
 urls[n]='https://clinicaltrials.gov/api/v2/studies/'+n
plos='https://journals.plos.org/plosone/article/'
for n in ['0202572','0268531','0045217','0037149','0135047']:
 urls['pl_'+n]=plos+'file?id=10.1371/journal.pone.'+n+'&type=manuscript'
for n,j in [('0037149','006'),('0135047','002')]:
 urls[f'panel_{n}_{j}']=plos+f'figure/image?size=original&id=10.1371/journal.pone.{n}.g{j}'
urls['msu_table']=plos+'file?id=10.1371/journal.pone.0117770.s001&type=supplementary'
def fetch(z):
 k,url=z;path=raw/k
 if not path.exists():
  for timeout in [25,45,60]:
   try:
    response=requests.get(url,timeout=timeout);response.raise_for_status();path.write_bytes(response.content);break
   except requests.RequestException:
    if timeout==60:raise
 print(k,path.stat().st_size,flush=True)
with ThreadPoolExecutor(max_workers=12) as ex:list(ex.map(fetch,urls.items()))
with gzip.open(raw/'pan_manifest','rt') as f:m=list(csv.DictReader(f,delimiter='\t'))
for k,ph in {'urate':'30880','gout':'274.1','gout2':'M10','creatinine':'30700'}.items():
 v=next(x for x in m if x['phenocode']==ph and x['pheno_sex']=='both_sexes');base='s3://pan-ukb-us-east-1/'
 (raw/(k+'.url')).write_text(v['aws_path'].replace(base,release)); fetch((k+'.tbi',v['aws_path_tabix'].replace(base,release)))
 print('Pan-UKB metadata',k,{a:v[a] for a in ['description','phenotype_qc_EUR','n_cases_EUR','n_controls_EUR']})
