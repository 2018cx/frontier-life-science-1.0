import gemmi
from Bio import Align
from Bio.Align import substitution_matrices
b=gemmi.cif.read('/app/data/raw/pdb/3OG7.cif').sole_block()
seq=b.find_values('_entity_poly.pdbx_seq_one_letter_code')[0].replace('\n','').replace(';','')
ref=''.join(l.strip() for l in open('/app/data/raw/pdb/P15056.fasta') if not l.startswith('>'))
print('construct len',len(seq),'UniProt P15056 len',len(ref))
al=Align.PairwiseAligner(); al.mode='local'; al.open_gap_score=-11; al.extend_gap_score=-1
al.substitution_matrix=substitution_matrices.load('BLOSUM62')
a=al.align(seq,ref)[0]
sblk,rblk=a.aligned[0],a.aligned[1]
print('score',a.score,'aligned ref range',rblk[0][0]+1,'-',rblk[-1][1])
mapping={}
for (ss,se),(rs,re) in zip(sblk,rblk):
    for k in range(se-ss):
        mapping[ss+k+1]=rs+k+1
diffs=[(k,seq[k-1],ref[mapping[k]-1],mapping[k]) for k in sorted(mapping) if seq[k-1]!=ref[mapping[k]-1]]
print('differences (construct idx, construct aa, BRAF aa, BRAF pos):',diffs)
print('unmapped construct positions:',[k for k in range(1,len(seq)+1) if k not in mapping])
# author numbering: construct index 18 == auth 449 (from _struct_ref_seq) -> check
st=gemmi.read_structure('/app/data/raw/pdb/3OG7.cif')
ch=st[0]['A']
auth={r.seqid.num:r.name for r in ch}
from gemmi import find_tabulated_residue as f
for pos in (600,):
    # construct index for auth 600
    cons_idx=pos-449+18
    print('auth',pos,'-> construct idx',cons_idx,'construct aa',seq[cons_idx-1],'UniProt pos',mapping.get(cons_idx),'UniProt aa',ref[mapping[cons_idx]-1],'modelled:',pos in auth, auth.get(pos))
print('modelled range',min(auth),max(auth))
