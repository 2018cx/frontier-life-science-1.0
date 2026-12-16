from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.Data.PDBData import protein_letters_3to1
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio import SeqIO
import json
p=MMCIFParser(QUIET=True);c=next(iter(p.get_structure('6H7M','/app/data/6H7M.cif')))['A'];rr=[r for r in c if is_aa(r,standard=True)]
ts=''.join(protein_letters_3to1[r.resname] for r in rr)
hs=str(next(SeqIO.parse('/app/data/ADRB1_P08588.fasta','fasta')).seq)
a=PairwiseAligner();a.mode='global';a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-10;a.extend_gap_score=-0.5
al=a.align(ts,hs)[0];map_t={}
for (t0,t1),(h0,h1) in zip(al.aligned[0],al.aligned[1]):
 for i,j in zip(range(t0,t1),range(h0,h1)):map_t[i]=j
contacts=json.load(open('/app/data/pdb_contacts.json'))['6H7M']['A']['contacts']
rows=[]
for x in contacts:
 r=x['res'];aa=r[:3];num=int(r[3:]);i=next(k for k,z in enumerate(rr) if z.resname==aa and z.id[1]==num);j=map_t.get(i)
 rows.append({'turkey_pdb':r,'human_uniprot_pos':None if j is None else j+1,'human_residue':None if j is None else hs[j],'identity':None if j is None else (hs[j]==protein_letters_3to1[aa])})
print(json.dumps(rows,indent=2));print('mapped',sum(x['identity'] is not None for x in rows),'identical',sum(bool(x['identity']) for x in rows))
open('/app/data/turkey_to_human_adrb1_contacts.json','w').write(json.dumps(rows,indent=2))
