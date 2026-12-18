from pathlib import Path
from Bio import SeqIO,Align
from Bio.Align import PairwiseAligner
RAW=Path('/app/data/raw');DER=Path('/app/data/derived')
q=str(next(SeqIO.parse(RAW/'uniprot_P06280.fasta','fasta')).seq);t=str(next(SeqIO.parse(RAW/'uniprot_P17050.fasta','fasta')).seq)
al=PairwiseAligner(substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),mode='global',open_gap_score=-11,end_gap_score=-1)
a=al.align(q,t)[0]
rows=[]
for k,track in enumerate(a.indices):
 print(k,track.shape,track[:2])
# easier use summary next zeros dx compiled API current shape correct
print(a.indices.shape,a.indices.dtype)
for x in a.indices:
 print(type(x),len(x),x[:6])
print('repr',str(a)[:2000])
