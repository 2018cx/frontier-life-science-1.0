from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
import pandas as pd,os
AA3=set(['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'])
def seq(c): return ''.join(seq1(r.resname) for r in c if r.id[0]==' ' and r.resname in AA3)
u=''.join(x.strip() for x in open('uniprot_fasta') if not x.startswith('>'))
al=PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-2; al.extend_gap_score=-.5
rows=[]
for pid,ch in [('1N8Z','C'),('6BGT','C'),('6OGE','A'),('7MN8','B'),('8PWH','E'),('8Q6J','E')]:
 s=MMCIFParser(QUIET=True).get_structure(pid,f'pdb/{pid}.cif')[0][ch]; q=seq(s); z=al.align(q,u)[0]; m=n=0; blocks=[]
 for (sa,ea),(sb,eb) in zip(*z.aligned):
  blocks.append((sa,ea,sb,eb))
  for i,j in zip(range(sa,ea),range(sb,eb)): n+=1;m+=q[i]==u[j]
 rows.append({'pdb':pid,'chain':ch,'pdb_length':len(q),'aligned_residues':n,'identical_residues':m,'identity':m/n,'uniprot_span':f'{blocks[0][2]+1}-{blocks[-1][3]}' if blocks else None,'pdb_first':q[:10],'uniprot_first':u[:10]})
print(pd.DataFrame(rows).to_string(index=False)); pd.DataFrame(rows).to_csv('structure_her2_uniprot_alignment.tsv',sep='\t',index=False)
