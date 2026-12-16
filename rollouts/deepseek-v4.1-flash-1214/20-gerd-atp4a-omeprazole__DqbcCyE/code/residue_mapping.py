from Bio.PDB import PDBParser,PPBuilder
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio import SeqIO
import json
human=str(next(SeqIO.parse('/app/analysis/ATP4A_human.fasta','fasta')).seq)
chain=PDBParser(QUIET=True).get_structure('x','/app/analysis/data/5YLU.pdb')[0]['A']
al=PairwiseAligner();al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-11;al.extend_gap_score=-1
found=[]
for pep in PPBuilder().build_peptides(chain):
 seq=str(pep.get_sequence())
 a=al.align(seq,human)[0]
 mp={}
 for (qs,qe),(ts,te) in zip(a.aligned[0],a.aligned[1]):
  for i in range(qe-qs):mp[qs+i]=ts+i+1
 for j,r in enumerate(pep):
  if r.resname=='CYS' and r.id[1] in (813,822,892):
   hp=int(mp[j]);found.append({'structure_chain':'A','structure_residue':r.id[1],'structure_seq_aa':r.resname,'human_position':hp,'human_aa':human[hp-1]})
out={'mapped_cysteines':sorted(found,key=lambda x:x['structure_residue'])}
json.dump(out,open('/app/analysis/residue_mapping_results.json','w'),indent=2)
print(json.dumps(out,indent=2))
