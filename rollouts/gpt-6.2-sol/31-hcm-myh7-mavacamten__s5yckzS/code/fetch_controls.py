from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,gemmi
from fetch_core import get,D
ids=['8ACT','8EFD','8EFE','8EFH','8EFI','8ENC','8G4L','8ZB7','8ZI9','9HTF','9HTG','9I8P','9TPJ','9TPK','9TPL','9YOP','9YP4','9YRG','9YRH']
def run(p):
 get((p+'.cif.gz',f'https://files.rcsb.org/download/{p}.cif.gz'))
 b=gemmi.cif.read(str(D/(p+'.cif.gz'))).sole_block()
 print(p,'CONTROL',b.find_value('_struct.title'),list(b.find_values('_pdbx_entity_nonpoly.comp_id')),list(b.find_values('_em_3d_reconstruction.resolution')))
with ThreadPoolExecutor(max_workers=15) as e:list(e.map(run,ids))
