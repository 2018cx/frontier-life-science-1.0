from pathlib import Path
from Bio import PDB
from Bio.Data import IUPACData
import gzip,json
for pid in ['8XFD','9VXP','9WDO','9WEZ','2VGB','4IMA','14CK']:
 p=Path(f'/app/data/raw/rcsb/entity_{pid}_1.json')
 if p.exists():
  j=json.loads(p.read_text());s=j['entity_poly']['pdbx_seq_one_letter_code_can']
  print(pid,'canonical',len(j['entity_poly']['pdbx_seq_one_letter_code']),'observed',len(s),s[:65],s[-35:])
  print('seq scheme',j.get('rcsb_polymer_entity_container_identifiers',{}).get('reference_sequence_identifiers'))
 with gzip.open(f'/app/data/raw/rcsb/{pid}.cif.gz','rt') as f: st=PDB.MMCIFParser(QUIET=True).get_structure(pid,f)
 aa=[r for r in st[0]['A'] if r.id[0]==' ']
 print('A residues',len(aa),aa[0].id,aa[-1].id,'ranges',[(r.id[1],r.resname) for r in aa[:5]+aa[-5:]])
