import os,requests,concurrent.futures as cf,importlib.util as i
os.chdir('/app/analysis')
print({m:bool(i.find_spec(m)) for m in 'rdkit pandas scipy Bio gemmi'.split()})
def get(t):
 k,u=t
 try:
  r=requests.get(u,timeout=25);print(k,r.status_code,len(r.content),flush=True)
  if r.ok:open(k,'wb').write(r.content)
 except Exception as e: print(k,str(e)[:80])
urls={'dep':'https://depmap.org/portal/api/download/files','uni':'https://rest.uniprot.org/uniprotkb/O14744.json','chem':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/pemrametostat/property/IsomericSMILES,InChIKey/JSON','fig':'https://api.figshare.com/v2/articles/25880521','map':'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/O14744','smi':'https://files.wwpdb.org/pub/pdb/data/monomers/Components-smiles-stereo-oe.smi'}
urls.update({p:'https://files.rcsb.org/download/'+p+'.pdb' for p in ['4GQB','5FA5','6CKC','6V0P','6V0O','6V0N','5C9Z']})
with cf.ThreadPoolExecutor(14) as ex:list(ex.map(get,urls.items()))
import json
for k in ['dep','chem','fig','map','uni']:
 if os.path.exists(k):
  a=json.load(open(k));print(k, str(a)[:350] if k!='uni' else [x['id'] for x in a['uniProtKBCrossReferences'] if x['database']=='PDB'])
  if k=='fig':print([(x['name'],x['id']) for x in a['files'] if x['name'].startswith(('Model','CRISPRGene','OmicsExpression','OmicsCNGene','OmicsMut'))])
for p in urls:
 if len(p)==4 and p[0].isdigit() and os.path.exists(p):print(p,set(l[17:20] for l in open(p) if l.startswith('HETATM')))
