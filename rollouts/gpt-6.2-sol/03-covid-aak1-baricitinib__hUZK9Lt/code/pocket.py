from pathlib import Path
from Bio.PDB import MMCIFParser, Superimposer, is_aa
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner, substitution_matrices
import numpy as np
p=Path(__file__).parent
parser=MMCIFParser(QUIET=True)
ref=parser.get_structure('bmp',p/'raw'/'4w9x.cif')[0]['A']; query=parser.get_structure('aak1',p/'raw'/'4wsq.cif')[0]['A']
def residues(c):return [r for r in c if r.id[0]==' ' and is_aa(r,standard=True) and 'CA' in r]
a,b=residues(ref),residues(query); s,t=[''.join(seq1(r.resname) for r in c) for c in (a,b)]
aligner=PairwiseAligner(); aligner.substitution_matrix=substitution_matrices.load('BLOSUM62'); aligner.open_gap_score=-10; aligner.extend_gap_score=-.5
aln=aligner.align(s,t)[0]; pairs={i:j for i,j in aln.indices.T if i>=0 and j>=0}; print('Aligned coordinates',len(pairs),'identical',sum(s[i]==t[j] for i,j in pairs.items()))
l=next(r for r in ref if r.resname=='3JW'); lig=[v.coord for v in l.get_atoms() if v.element not in {'H','D'}];
near=[]
for i,r in enumerate(a):
    q=[v.coord for v in r if v.element not in {'H','D'}]; dist=np.linalg.norm(np.array(q)[:,None,:]-np.array(lig)[None,:,:],axis=-1).min()
    if dist<=4.0 and i in pairs: near.append(i); print('contact',r.resname,r.id[1],'=>',b[pairs[i]].resname,b[pairs[i]].id[1],round(dist,3))
print('mapped neighbors',len(near),'identical',sum(s[i]==t[pairs[i]] for i in near)); sup=Superimposer(); sup.set_atoms([a[i]['CA'] for i in near],[b[pairs[i]]['CA'] for i in near]); print('local aligned CA rmsd (angstrom)',sup.rms)
