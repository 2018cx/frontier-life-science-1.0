from pathlib import Path
import requests,re,hashlib
from Bio.PDB import PDBParser,NeighborSearch
from xml.etree import ElementTree as ET
import numpy as np
D=Path('/app/data')
for pdb in ['5HES']:
 p=D/'5hes.pdb'
 r=requests.get('https://files.rcsb.org/view/'+pdb+'.pdb',timeout=120);r.raise_for_status();p.write_bytes(r.content)
 r=requests.get('https://files.rcsb.org/pub/pdb/validation_reports/'+pdb.lower()+'_validation.xml.gz',timeout=120)
 print('download coordinates',pdb,len(r.content),r.status_code)
 if r.status_code==200:
  import gzip
  (D/'5hes_validation.xml').write_bytes(gzip.decompress(r.content))
 lines=p.read_text().splitlines()
 print('Header/title lines\n', '\n'.join(lines[:22]));
 print('Biomolecules\n','\n'.join(x for x in lines if x.startswith(('COMPND','REMARK 350'))))
 print('SEQADV\n','\n'.join(x for x in lines if x.startswith('SEQADV')))
 print('GLU/VAL 600 coords\n','\n'.join(x for x in lines if x.startswith('ATOM') and x[22:26].strip()=='600'))
 print('missing600\n','\n'.join(x for x in lines if x.startswith('REMARK') and ' 600 ' in x))
 print('E305 deg',hashlib.sha256(p.read_bytes()).hexdigest())
