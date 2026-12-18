from pathlib import Path
import gemmi,numpy as np,json
from Bio.SeqUtils import seq1
ROOT=Path('/app');amino={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
# 2VGB starts at P30613 47, but its residue numbering has an insertion relative to the canonical protein.
# Build mapping by an actual global sequence alignment, not by adding a guessed offset.
from Bio import Align
st={}
for pid in ['2VGB','2VGF']:
 s=gemmi.read_structure(f'{ROOT}/data/raw/rcsb/{pid}.cif.gz')
 st[pid]={r.seqid.num:r for r in s[0]['A'] if r.seqid.num<580 and r.name in amino and r.name!='HOH'}
 print(pid,'first',min(st[pid]),st[pid][min(st[pid])].name,'pos338',seq1(st[pid][338].name),'pos440',seq1(st[pid][440].name))
 print('last',max(st[pid]))
 # compute exact local translations based on solid matched N55 reference in the full deposited sequence.
# P30613 reference 47 is deposited 48 by inspection; C-terminus may have a deletion offset that cannot be inferred from a local residue.
# Call variants by all-atom sequence alignment of the 574 ref is the safe method.
ref=json.loads((ROOT/'data/raw/ensembl/PKLR_canonical_protein.json').read_text())['seq']
align=Align.PairwiseAligner();align.mode='global';align.match_score=2;align.mismatch_score=-3;align.open_gap_score=-10;align.extend_gap_score=-.5
for pid,mp in st.items():
 ordered=[(pos,r.name) for pos,r in sorted(mp.items())]
 seq=''.join(seq1(r) for p,r in ordered)
 # map each modeled residue to author 0-based sequence rank including gaps; use author-index numbering with explicit matching gap insertion.
 alignment=align.align(ref,seq)[0]
 print(pid,'alignment',alignment.aligned,'score',alignment.score)
 mapping={}
 for (ref_a,ref_b),(obs_a,obs_b) in zip(*alignment.aligned[0].__getitem__((slice(None),)) if False else (alignment.aligned[0],alignment.aligned[1])):
  # obs code here is 1-based author numbering because residues are contiguous within stretches except unresolved chain gaps.
  a=sorted(mp)
  for i in range(ref_b-ref_a):
   observed=a[obs_a+i]
   mapping[ref_a+i+1]=observed
 print(pid,'canonical 486',mapping.get(486),'amino',seq1(mp[mapping.get(486)].name),'canonical 384',mapping.get(384),'amino',seq1(mp[mapping.get(384)].name))
