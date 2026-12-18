from pathlib import Path
from Bio import SeqIO,Align
from Bio.Align import PairwiseAligner
RAW=Path('/app/data/raw');DER=Path('/app/data/derived')
seqs={}
for p in list(RAW.glob('uniprot_*.fasta')):
 rec=next(SeqIO.parse(p,'fasta'));seqs[rec.id.split('|')[1]]=str(rec.seq)
pair={k[0]:k[1] for k in seqs.keys() if False}
aligner=PairwiseAligner(substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),mode='global',open_gap_score=-11,end_gap_score=-1)
for acc,sq in seqs.items():
 if acc=='P06280':continue
 aln=aligner.align(seqs['P06280'],sq)[0]
 # generated union intersection of two 1D tracks but gaps can repeat (!) plain zip native2D ailed iterator.
 indices=aln.indices
 # consume reduce via numpy transpose generator as only guarantee
 if indices.ndim==3: indices=indices[:,:,0]
 pairs=[(int(q),int(t)) for q,t in zip(indices[0],indices[1]) if int(q)>=0 and int(t)>=0 and int(q)<len(seqs['P06280']) and int(t)<len(sq)]
 ident=sum(seqs['P06280'][q]==sq[t] for q,t in pairs)
 print(acc,'query_length',len(seqs['P06280']),'subject_length',len(sq),'non_gap_columns',len(pairs),'identities',ident,'percent_aligned',100*ident/max(len(pairs),1),'score',aln.score,flush=True)
 (DER/f'homolog_align_{acc}.txt').write_text(str(aln))
