from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.PDBData import protein_letters_3to1
import json
p=MMCIFParser(QUIET=True)
def burdened(pdb,chain):
 c=next(iter(p.get_structure(pdb,f'/app/data/{pdb}.cif')))[chain]
 rr=[r for r in c if is_aa(r,standard=True)]
 return rr,''.join(protein_letters_3to1[r.resname] for r in rr)
h,hs=burdened('7DHI','R'); t,ts=burdened('6H7M','A')
a=PairwiseAligner();a.mode='global';a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-10;a.extend_gap_score=-0.5
al=a.align(hs,ts)[0]; blocks=al.aligned
# blocks shape 2 x nblocks: ranges for each seq
map_h_to_t={}
for (h0,h1),(t0,t1) in zip(blocks[0],blocks[1]):
 for i,j in zip(range(h0,h1),range(t0,t1)): map_h_to_t[i]=j
contacts=json.load(open('/app/data/pdb_contacts.json'))
hc={x['res'] for x in contacts['7DHI']['R']['contacts']}
tc={x['res'] for x in contacts['6H7M']['A']['contacts']}
def key(rr,i): return rr[i].resname+str(rr[i].id[1])
rows=[]
for i,r in enumerate(h):
 k=key(h,i)
 if k in hc:
  j=map_h_to_t.get(i)
  if j is not None:
   rows.append({'adrb2':k,'adrb1_aligned':key(t,j),'identity':r.resname==t[j].resname,'adrb1_is_contact':key(t,j) in tc})
  else:rows.append({'adrb2':k,'adrb1_aligned':None,'identity':False,'adrb1_is_contact':False})
print(json.dumps(rows,indent=2))
print('mapped',len(rows),'identical',sum(x['identity'] for x in rows),'both_contacts',sum(x['adrb1_is_contact'] for x in rows))
# also number conserved pocket positions among union contact positions
out={'adrb2_contacts':sorted(hc),'adrb1_contacts':sorted(tc),'mapped_contacts':rows,'n_adrb2_contacts':len(hc),'n_same_residue_at_aligned_position':sum(x['identity'] for x in rows),'n_adrb1_contact_at_aligned_position':sum(x['adrb1_is_contact'] for x in rows)}
open('/app/data/pdb_contact_compare.json','w').write(json.dumps(out,indent=2))
