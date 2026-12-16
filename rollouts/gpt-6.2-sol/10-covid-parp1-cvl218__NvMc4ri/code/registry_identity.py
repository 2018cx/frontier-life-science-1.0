import concurrent.futures,gzip,json,re
from pathlib import Path
import requests
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator, DataStructs
D=Path('data/raw')
keys={'ROBJKLPZIPNAMV','GPFWTAVHQKERKY'}
ccd=D/'ccd_inchikey.tsv.gz'; n=0; matches=[]
for line in gzip.open(ccd,'rt'):
 if line.startswith('data_'): code=line.split('_',1)[1].strip();n+=1
 if 'InChIKey' in line and any(k in line for k in keys):matches.append((code,line.strip()))
print('CCD scanned',n,'identity matches',matches)
fp=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
ms=[Chem.SDMolSupplier(str(D/n))[0] for n in ['cvl.sdf','3JD_ideal.sdf']]
print('CVL218 vs 3JD (niraparib) Morgan similarity',DataStructs.TanimotoSimilarity(*[fp.GetFingerprint(x) for x in ms]))
for n in ['cvl_identity.json','IQM_monomers.json','IQM_pdb_search.json']:
 print(n,json.loads((D/n).read_text()))
def registry(term):
 try:
  r=requests.get('https://clinicaltrials.gov/api/v2/studies',params={'query.term':term,'pageSize':100},timeout=12);r.raise_for_status();j=r.json(); (D/(term+'_ctr.json')).write_bytes(r.content)
  for s in j.get('studies',[]):
   p=s['protocolSection']; i=p['identificationModule']; print(term,i['nctId'],p.get('designModule',{}).get('phases'),i['briefTitle'],p['statusModule']['overallStatus'],s.get('hasResults'),flush=True)
  if not j.get('studies'):print(term,'no entries',flush=True)
 except Exception as e:print(term,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(registry,['CVL218','mefuparib','CVL-218']))
