'''Authoritative raw sequences and deposited PDB sequences; no docking or target-conclusion input.'''
import json,requests
from pathlib import Path
import numpy as np,pandas as pd,gemmi
from Bio import SeqIO
ROOT=Path('/app')
refs={a:str(next(SeqIO.parse(str(str(ROOT)/'data/raw')+'/'+a+'.fasta','fasta')).seq) for a in ['P23458','O60674','P52333','P29597']}
groups={'JAK1':('4L00','P23458'),'JAK2':('4FVP','O60674'),'TYK2':('6NZP','P29597')}
seqs={}
for gene,(p,acc) in groups.items():
 st=gemmi.read_structure(str(ROOT/'data/raw')+'/'+p+'.cif');ch=st[0][0];span=next(s for s in ch.subchains() if s.subchain_id()==ch.name)
 seq=gemmi.one_letter_code([r.name for r in span]);seqs[gene]=seq
 row={'gene':gene,'pdb':p,'accession':acc,'construct_match_ref_start':min(r.seqid.num for r in span),'match_ref_end':max(r.seqid.num for r in span),'n_model_residues':len(span),'n_deposited_residues':len(json.load(open(str(str(ROOT)/'data/raw')+'/'+p+'_polymer.json'))['entity_poly']['pdbx_seq_one_letter_code_can']),'unaligned_residues':0,'matching_model_positions':0}
 print(gene,p,row,flush=True)
al=__import__('Bio.Align',fromlist=['PairwiseAligner']).PairwiseAligner();al.mode='local';al.match_score=2;al.mismatch_score=-.5;al.open_gap_score=-5;al.extend_gap_score=-.2
for a in ['TYK2']:
 for b in ['JAK1','JAK2']:
  from Bio.Align import PairwiseAligner
  out=next(iter(al.align(seqs[a],seqs[b])));matches=[];deltas=[]
  for k in range(len(out.aligned[0])):
   i=out.aligned[0][k,0];j=out.aligned[1][k,0];ina=seqs[a][i];inb=seqs[b][j];matches.append((i,j,ina==inb))
  print('JH2',a,b,'n aligned',len(matches),'n matches',sum(m[2] for m in matches),'fraction',np.mean([m[2] for m in matches]));print(out)
  json.dump(matches,open(str(ROOT)/'analysis/tables/jh2_'+a+'_'+b+'_alignment.json','w'))
