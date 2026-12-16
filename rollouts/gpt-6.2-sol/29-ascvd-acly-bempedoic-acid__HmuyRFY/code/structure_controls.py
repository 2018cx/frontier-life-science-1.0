from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path
import numpy as np, pandas as pd, gzip, xml.etree.ElementTree as ET
from collections import defaultdict, Counter
from scipy.spatial.distance import cdist
p=Path('data/raw'); t=Path('analysis/tables'); c=MMCIF2Dict(str(p/'w1kcif')); d=MMCIF2Dict(str(p/'pdbs/9R90.cif'))
elt=dict(zip(c['_chem_comp_atom.atom_id'],c['_chem_comp_atom.type_symbol'])); n=defaultdict(set)
for a,b in zip(c['_chem_comp_bond.atom_id_1'],c['_chem_comp_bond.atom_id_2']):
 if {a,b}=={'S1','C22'}:continue
 n[a].add(b);n[b].add(a)
def walk(k):
 g={k}; todo=[k]
 while todo:
  for v in n[todo.pop()]-g:g.add(v);todo.append(v)
 return {x for x in g if elt[x]!='H'}
for key in ['S1','C22']:
 frag=walk(key);obs=frag&{a for i,a in zip(d['_atom_site.label_comp_id'],d['_atom_site.label_atom_id']) if i=='W1K'};print('W1K fragment at',key,'modeled',len(obs),'of',len(frag),sorted(obs));
val=ET.fromstring(gzip.open(p/'9r90val','rb').read());
for s in val.iter('ModelledSubgroup'):
 if s.get('resname')=='W1K':print('W1K validation',{k:s.get(k) for k in ('residue_inclusion','Q_score','mogul_rmsz_numbonds')})

def get(pdb,lig,ch,num):
 z=pd.read_csv(t/f'{pdb}_contacts.tsv',sep='\t');z=z[(z.ligand==lig)&(z.ligand_chain==ch)&(z.ligand_resnum==num)]; return set(zip(z.protein_resnum,z.protein_aa))
x=get('9R90','W1K','A',1202)
for key in [('6QFB','COA','A',1202),('8G1F','Q5B','A',1203),('8G1F','ACO','A',1204),('9R90','ADP','A',1201),('6QFB','FLC','B',1202)]:
 y=get(*key);print('W1K overlap (chain collapsed)',key,len(x&y),'of',len(x),'vs',len(y),sorted(x&y))
print('mmCIF specimen',d.get('_em_buffer.details'))
