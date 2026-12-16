from Bio.PDB import PDBParser
from Bio import SeqIO,Align
from Bio.PDB.Polypeptide import protein_letters_3to1
import re
p=PDBParser(QUIET=True); s=p.get_structure('x','/app/analysis/6F7B.pdb.dat'); c=s[0]['A']
seq=[]; nums=[]
for r in c:
 if r.id[0]==' ':
  try: seq.append(protein_letters_3to1[r.resname]); nums.append(r.id[1])
  except: pass
pdbseq=''.join(seq)
u=''.join(str(x.seq) for x in SeqIO.parse('/app/analysis/uniprot_fasta','fasta'))
print('pdb len',len(pdbseq),'uni len',len(u),'pdb range',nums[0],nums[-1])
aligner=Align.PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-5; aligner.extend_gap_score=-0.5
a=aligner.align(u,pdbseq)[0]; print(a.score); print(a)
# map pdb positions to uniprot using alignment coordinates
from Bio.Align import substitution_matrices
# manually parse aligned strings
lines=str(a).split('\n'); print(lines[:3])
