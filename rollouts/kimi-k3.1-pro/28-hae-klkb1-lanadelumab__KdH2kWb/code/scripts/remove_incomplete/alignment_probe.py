from Bio import Align
import gemmi
from Bio.Data import IUPACData
from Bio.SeqUtils import seq1
print('superpose?', [x for x in dir(gemmi) if 'super' in x.lower()])
print('3to1',IUPACData.protein_letters_3to1.keys())
for pdb,tch in [('4OGY','A'),('5F8Z','A'),('5TJX','A'),('6O1S','E')]:
 s=gemmi.read_structure('/app/data/structures/'+pdb+'.cif');s.setup_entities()
 r=[r for r in s[0][tch] if r.entity_type==gemmi.EntityType.Polymer]
 print(pdb,'n',len(r),'numrange',r[0].seqid.num,r[-1].seqid.num,'seq length',len(r))
 txt=''.join(seq1(r.name) for r in r)
 ca=''.join('X' if not r['CA'][0] else 'C' for r in r)
 print('missing CA',ca.count('X'),'sequence breaks',[(x.name,x.seqid.num) for x in r if not x['CA'][0]])
 print([x for x in dir(Align.PairwiseAlignment) if 'map' in x or 'seq' in x or 'align' in x])
print('download peptide chemical')
import requests
for e in ['5F8Z_2','6O1S_1','5TJX_1']:
 d=requests.get('https://data.rcsb.org/rest/v1/core/polymer_entity/'+e,timeout=60).json()
 print(e,d.get('entity_poly',{}),d.get('rcsb_polymer_entity_container_identifiers',{}).get('chem_comp_monomers'))
