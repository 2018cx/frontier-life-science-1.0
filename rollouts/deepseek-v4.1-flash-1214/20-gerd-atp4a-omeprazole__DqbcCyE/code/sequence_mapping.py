from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils import seq1
import json

def fasta(path):
 s=''.join(x.strip() for x in open(path) if not x.startswith('>'))
 return s

def seqres(path,chain):
 lines=[x for x in open(path) if x.startswith('SEQRES') and x[11]==chain]
 raw=''.join(x[19:70].strip() for x in lines).replace(' ',''); return ''.join(seq1(raw[i:i+3]) for i in range(0,len(raw),3))

def align_map(query,target):
 al=PairwiseAligner();al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-11;al.extend_gap_score=-1
 return al.align(query,target)[0]
out={}
for subunit in ['A','B']:
 q=seqres('/app/analysis/data/5YLU.pdb',subunit); t=fasta(f'/app/analysis/ATP4{subunit}_human.fasta')
 a=align_map(q,t)
 # a.aligned gives blocks query indices -> target indices; make mapping
 mp={}
 for (qs,qe),(ts,te) in zip(a.aligned[0],a.aligned[1]):
  for i in range(qe-qs):mp[qs+i]=ts+i+1
 position=813 if subunit=='A' else None
 out[subunit]={'structure_seqres_len':len(q),'human_len':len(t),'alignment_score':round(a.score,1),'identity':round(a.counts().identities/max(len(q),len(t)),3)}
 if position:
  out[subunit]['structure_Cys813_to_human_position']=int(mp.get(position-1))
  hp=int(mp[position-1]);out[subunit]['human_residue']=t[hp-1]+str(hp)
json.dump(out,open('/app/analysis/sequence_mapping_results.json','w'),indent=2)
print(json.dumps(out,indent=2))
