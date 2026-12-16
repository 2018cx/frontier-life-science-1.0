from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path
import requests,concurrent.futures,json,gzip
R=Path('data/raw/pdbs');ids=[v['identifier'] for v in json.load(open('data/raw/rcsb'))['result_set']]
def f(k):
 p=R/f'{k}.cif'
 if not p.exists():
  for u in [f'https://www.ebi.ac.uk/pdbe/entry-files/download/{k.lower()}.cif',f'https://files.rcsb.org/download/{k}.cif.gz',f'https://files.wwpdb.org/pub/pdb/data/structures/divided/mmCIF/{k[1:3].lower()}/{k.lower()}.cif.gz']:
   try:
    r=requests.get(u,timeout=8);r.raise_for_status();p.write_bytes(gzip.decompress(r.content) if r.content.startswith(b'\x1f\x8b') else r.content);break
   except Exception:continue
 if not p.exists():return (k,'missing','')
 d=MMCIF2Dict(str(p)); a=d.get('_chem_comp.id',[]);b=d.get('_chem_comp.formula',[]);t=d.get('_chem_comp.type',[]);return (k,'ok','; '.join(f'{i}:{x}' for i,x,ty in zip(a,b,t) if 'peptide linking' not in ty.lower() and i!='HOH'))
with concurrent.futures.ThreadPoolExecutor(12) as e:out=list(e.map(f,ids))
print('queried',len(ids),'parsed',sum(r[1]=='ok' for r in out))
with open('analysis/tables/struct_inventory.tsv','w') as fo:
 print('PDB\tstatus\tnonpeptide_formulas',file=fo)
 for row in out:print(*row,sep='\t',file=fo)
for row in out:print(*row)
