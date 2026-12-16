from structure import get, search, term
from concurrent.futures import ThreadPoolExecutor
import requests,pathlib, h5py
p=pathlib.Path('data/raw')
base='https://data.rcsb.org/rest/v1/core/'
U=['2WGJ','2XP2','3CZD','3UO9','3VOY','5JYO','5WJ6','7RGG','9PIA','8GWR']
def inspect(pid):
 e=get(pid+'_entry.json',base+'entry/'+pid); ids=e['rcsb_entry_container_identifiers']; print(pid,'resolution',e['rcsb_entry_info'].get('resolution_combined'),'nonpoly',ids.get('non_polymer_entity_ids'),flush=True)
 for i in ids.get('polymer_entity_ids',[]):
  m=get(f'{pid}_poly_{i}.json',base+f'polymer_entity/{pid}/{i}'); print(pid,i,m['rcsb_polymer_entity_container_identifiers'].get('reference_sequence_identifiers'),flush=True)
 for i in ids.get('non_polymer_entity_ids',[]):
  m=get(f'{pid}_lig_{i}.json',base+f'nonpolymer_entity/{pid}/{i}'); print(pid,i,m['pdbx_entity_nonpoly']['comp_id'],flush=True)
with ThreadPoolExecutor(max_workers=7) as e:list(e.map(inspect,U))
