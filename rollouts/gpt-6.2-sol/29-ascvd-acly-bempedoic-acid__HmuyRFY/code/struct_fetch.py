import json,requests,concurrent.futures,os
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
ids=[v['identifier'] for v in json.load(open('data/raw/rcsb'))['result_set']]
os.makedirs('data/raw/pdbs',exist_ok=True)
def f(k):
 try:
  p=f'data/raw/pdbs/{k}.cif';r=requests.get(f'https://files.rcsb.org/download/{k}.cif.gz',timeout=20); r.raise_for_status()
  import gzip
  raw=gzip.decompress(r.content);open(p,'wb').write(raw); d=MMCIF2Dict(p)
  a=d.get('_chem_comp.id',[]); b=d.get('_chem_comp.name',[]); t=d.get('_chem_comp.type',[])
  h=[(i,n) for i,n,ty in zip(a,b,t) if 'peptide linking' not in ty.lower() and i!='HOH']; print(k,d.get('_exptl.method'),d.get('_refine.ls_d_res_high',d.get('_em_3d_reconstruction.resolution')),h,flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(12) as ex:list(ex.map(f,ids))
