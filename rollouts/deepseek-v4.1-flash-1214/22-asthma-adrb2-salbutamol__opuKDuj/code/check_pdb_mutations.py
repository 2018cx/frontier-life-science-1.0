from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.Data.PDBData import protein_letters_3to1
from Bio import SeqIO
wt=str(next(SeqIO.parse('/app/data/ADRB2_P07550.fasta','fasta')).seq)
c=next(iter(MMCIFParser(QUIET=True).get_structure('7DHI','/app/data/7DHI.cif')))['R']
rr=[r for r in c if is_aa(r,standard=True)]
st=''.join(protein_letters_3to1[r.resname] for r in rr)
a=PairwiseAligner();a.mode='global';a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-10;a.extend_gap_score=-0.5
al=a.align(wt,st)[0];mut=[];mapped=[]
for (w0,w1),(s0,s1) in zip(al.aligned[0],al.aligned[1]):
 for i,j in zip(range(w0,w1),range(s0,s1)):
  mapped.append((rr[j].id[1],wt[i],st[j]))
  if wt[i]!=st[j]:mut.append({'pdb_resnum':rr[j].id[1],'wt':wt[i],'observed':st[j]})
print('mapped',len(mapped),'mutations',len(mut));print(mut)
open('/app/data/7dhi_mutations.json','w').write(__import__('json').dumps({'mapped_residues':len(mapped),'mutations':mut},indent=2))
