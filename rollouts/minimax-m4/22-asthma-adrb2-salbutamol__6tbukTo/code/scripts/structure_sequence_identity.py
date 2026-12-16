#!/usr/bin/env python3
from Bio.PDB import MMCIFParser
from Bio import SeqIO
from Bio.Align import PairwiseAligner,substitution_matrices
THREE={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
refs={acc:str(next(SeqIO.parse(f'analysis/raw/uniprot_{acc}.fasta','fasta')).seq) for acc in ['P07550','P08588']}
a=PairwiseAligner();a.mode='global';a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-10;a.extend_gap_score=-.5
for pid,ch in [('7DHI','R'),('2Y04','A'),('6H7M','A')]:
 m=MMCIFParser(QUIET=True).get_structure(pid,f'analysis/raw/{pid}.cif')[0]
 seq=''.join(THREE[r.resname] for r in m[ch] if r.id[0]==' ' and r.resname in THREE)
 print(pid,ch,'coordinate_sequence_length',len(seq))
 for acc,ref in refs.items():
  al=a.align(ref,seq)[0];matches=sum(ref[i]==seq[j] for (i0,i1),(j0,j1) in zip(*al.aligned) for i,j in zip(range(i0,i1),range(j0,j1)));aligned=sum(i1-i0 for i0,i1 in al.aligned[0]);print(' ',acc,'matches',matches,'aligned',aligned,'identity',matches/aligned)
