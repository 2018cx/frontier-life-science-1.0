from Bio.PDB import MMCIFParser,Superimposer
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from scipy.spatial.distance import cdist
import numpy as np
from pathlib import Path
raw=Path('/app/data/raw')
out=Path('/app/analysis/tables')
def chain_seq(ch):
 rs=[r for r in ch if r.id[0]==' ' and 'CA' in r]
 return rs,''.join(seq1(r.resname) for r in rs)
ref=MMCIFParser(QUIET=True).get_structure('ref',raw/'8HEZ.cif')[0]['A']; rrs,rseq=chain_seq(ref)
lig=[r for r in ref if r.resname=='LE6']; la=[a for r in lig for a in r if a.element not in ['H','D']]
pa=[a for r in ref if r.id[0]==' ' for a in r if a.element not in ['H','D']]
D=cdist(np.array([a.coord for a in la]),np.array([a.coord for a in pa]))
by={}
for j,a in enumerate(pa):
 d=D[:,j].min()
 if d<4.1:
  r=a.parent; by[(r.id[1],r.resname)]=min(by.get((r.id[1],r.resname),100),d)
with open(out/'dapagliflozin_contacts.tsv','w') as f:
 f.write('SGLT2_residue\tmin_heavy_atom_distance_A\n')
 for (n,res),d in sorted(by.items()):f.write(f'{res}{n}\t{d:.2f}\n')
# Map PDB author numbering to sequence ordinal and then ortholog position
s1=''.join(__import__('Bio.SeqUtils',fromlist=['seq1']).seq1(r.resname) for r in rrs)
import requests
q=''.join(requests.get('https://rest.uniprot.org/uniprotkb/P13866.fasta').text.splitlines()[1:])
al=PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-1;al.open_gap_score=-8;al.extend_gap_score=-.5
a=al.align(s1,q)[0]; m={}
for (i,j),(k,l) in zip(*a.aligned):
 for x in range(i,j):m[x+1]=k+x-i+1
num_to_idx={r.id[1]:i+1 for i,r in enumerate(rrs)}
with open(out/'pocket_ortholog.tsv','w') as f:
 f.write('SGLT2_residue\tSGLT2_position\tSGLT1_residue\tSGLT1_position\tmin_distance_A\n')
 for (n,res),d in sorted(by.items()):
  ix=num_to_idx[n]; pos=m.get(ix); aa=q[pos-1] if pos else '?'
  f.write(f'{res}\t{n}\t{aa}\t{pos or "NA"}\t{d:.2f}\n')
# Similarity of inhibitor complex to inward apo / occluded substrate references, sequence-aligned CA RMSD.
for sid in ['7YNK','7YNJ']:
 ch=MMCIFParser(QUIET=True).get_structure(sid,raw/f'{sid}.cif')[0]['A']; trs,tseq=chain_seq(ch)
 b=PairwiseAligner();b.mode='global';b.match_score=2;b.mismatch_score=-1;b.open_gap_score=-8;b.extend_gap_score=-.5
 z=b.align(rseq,tseq)[0]; pairs=[]
 for (i,j),(k,l) in zip(*z.aligned):
  pairs += [(rrs[x]['CA'],trs[k+x-i]['CA']) for x in range(i,j)]
 sup=Superimposer();sup.set_atoms([v for u,v in pairs],[u for u,v in pairs]);print(sid,'matched CA',len(pairs),'RMSD_A',sup.rms)
 print('ref seq',len(rseq),'comp seq',len(tseq))
