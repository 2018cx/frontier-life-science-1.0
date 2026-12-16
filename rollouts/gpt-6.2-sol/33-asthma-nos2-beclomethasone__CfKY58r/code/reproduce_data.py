"""Re-fetch public inputs used in the report. GEO SOFT files are large."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
P=Path('/app/data/raw'); P.mkdir(parents=True,exist_ok=True)
geo='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?form=text&view=full&targ=all&acc='; pub='https://pubchem.ncbi.nlm.nih.gov/rest/pug/'
sources={
 'matrix_query.txt':geo+'GSE4302',
 **{f'{g}.soft':geo+g for g in ['GSE43696','GSE67472','GSE41904']},
 'GSE113185_Study1_combined.counts.txt.gz.geo':'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE113185&format=file&file=GSE113185_Study1_combined.counts.txt.gz',
 'gene_ncbi':'https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id/4842,4843,4846,10631,1179,5055,6175,10344,9021',
 'INO102141.pdf':'https://filehosting-v2.pharmacm.com/api/Attachment/Download?tenantId=80217381&parentIdentifier=INO102141&attachmentIdentifier=305eb8fa-1512-4001-bc70-995ac4cc3101&fileName=gsk-102141-synopsis-redact.pdf&versionIdentifier=',
 'NCT00394329.data':'https://clinicaltrials.gov/api/v2/studies/NCT00394329',
 'assay.txt':pub+'assay/target/geneid/4843/aids/JSON',
 **{f'{cid}.aids.json':pub+f'compound/cid/{cid}/aids/JSON' for cid in [20469,21700,62965]},
 'beclo21aids':pub+'compound/cid/9934186/aids/JSON',
 **{k:pub+f'compound/name/{name}/property/Title,InChIKey,MolecularFormula/JSON' for k,name in {'cid.txt':'beclomethasone%20dipropionate','cid2.txt':'beclomethasone','cid3.txt':'beclomethasone%2017-monopropionate','21mp':'beclomethasone%2021-monopropionate'}.items()},
 'tox_control':pub+'assay/aid/2283431/CSV?cid=20469,21700,5743,5794',
 'GR450full':pub+'assay/aid/450/CSV?cid=20469,5794',
}
def get(pair):
 n,url=pair; dst=P/n
 if dst.exists(): return
 tmp=P/(n+'.tmp')
 with requests.get(url,stream=True,timeout=150) as r:
  if not (n=='beclo21aids' and r.status_code==404):r.raise_for_status()
  with tmp.open('wb') as f:
   for chunk in r.iter_content(1024**2):f.write(chunk)
 tmp.replace(dst)
 print(n,dst.stat().st_size,flush=True)
if __name__=='__main__':
 with ThreadPoolExecutor(6) as ex:list(ex.map(get,sources.items()))
