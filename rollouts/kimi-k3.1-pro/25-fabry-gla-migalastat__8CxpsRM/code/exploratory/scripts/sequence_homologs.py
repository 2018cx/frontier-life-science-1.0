from pathlib import Path
from Bio import SeqIO
from Bio import Align
from Bio.Align import PairwiseAligner
import gemmi,collections,pandas as pd,json,numpy as np
RAW=Path('/app/data/raw');DER=Path('/app/data/derived')
seq={r.id.split('|')[1]:str(r.seq) for r in SeqIO.parse(RAW/'uniprot_P06280.fasta','fasta') for i in [0]}
for p in ['P17050','P54803','P06278','P10253','P07911','P10599','P12544','P04062','P36808']:
 for r in SeqIO.parse(RAW/f'uniprot_{p}.fasta','fasta'):seq[p]=str(r.seq)
aligner=PairwiseAligner();aligner.substitution_matrix=Align.substitution_matrices.load('BLOSUM62');aligner.mode='global';aligner.open_gap_score=-11;aligner.end_gap_score=-1
for acc,s in seq.items():
 if acc=='P06280':continue
 al=aligner.align(seq['P06280'],s)[0]
 indices=al.indices.T
 match=[(i,j) for i,j in zip(indices[0],indices[1]) if i<len(seq['P06280']) and j>=0 and i>=0 and j<len(s)]
 ident=sum(seq['P06280'][i]==s[j] for i,j in match)
 print(acc,'querylen',len(seq['P06280']),'targetlen',len(s),'aligned_non_gaps',len(match),'identities',ident,'identity%',100*ident/len(match),'score',al.score)
 with (DER/f'sequence_global_{acc}.txt').open('w') as f:f.write(str(al))
 # current insertion template identity per mature centered chunk only query aligned no-origin
# Additional DGJ ligand inventory parsed primary deposited atoms and cross-reference polymers
for ent in json.loads((RAW/'rcsb_DGJ_InChI_key_search.json').read_text())['result_set']:
 p=ent['identifier'];st=gemmi.read_structure(str(RAW/f'{p}.cif'));st.setup_entities();m=st[0]
 print('DGJ',p,[(ch.name,r.name,int(r.seqid.num),sum(a.element.name!='H' for a in r)) for ch in m for r in ch if r.name in ['DGJ','NOJ']],flush=True)
