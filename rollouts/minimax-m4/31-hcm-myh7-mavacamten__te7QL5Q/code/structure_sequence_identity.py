"""Independently align polymer sequences to UniProt P12883 (local alignment)."""
import json,requests,netutil
from Bio import Align
import pandas as pd
u=json.load(open('/app/data/uniprot_P12883.json'))['sequence']['value']
aligner=Align.PairwiseAligner(); aligner.mode='local'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-3; aligner.extend_gap_score=-0.5
rows=[]
for sid in ['9GZ2','9GZ1','9YP9','9YR7','8QYR','8QYQ','31GZ','31GY','9I8P','9TPJ','9YOP','9YRG']:
 j=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{sid}/1',timeout=60).json()
 seq=j['entity_poly']['pdbx_seq_one_letter_code_can'].replace('\n','').replace(' ','')
 al=aligner.align(u,seq)[0]
 matches=0; aligned=0; ur=[]; cr=[]
 for (a0,a1),(b0,b1) in zip(*al.aligned):
  ur.append((int(a0),int(a1))); cr.append((int(b0),int(b1)))
  for x,y in zip(u[a0:a1],seq[b0:b1]):
   aligned+=1; matches+=int(x==y)
 rows.append({'entry':sid,'construct_length':len(seq),'uniprot_length':len(u),'aligned_residues':aligned,'identical_residues':matches,'identity_over_aligned':matches/aligned if aligned else None,'uniprot_aligned_start':ur[0][0]+1 if ur else None,'uniprot_aligned_end':ur[-1][1] if ur else None,'construct_aligned_start':cr[0][0]+1 if cr else None,'construct_aligned_end':cr[-1][1] if cr else None,'uniprot_coverage':aligned/len(u),'source_organism':';'.join(sorted(set(x.get('scientific_name','') for x in j.get('rcsb_entity_source_organism',[]) if x.get('scientific_name')))),'uniprot_ids':','.join(j.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids',[]) or [])})
 print(sid,rows[-1],flush=True)
pd.DataFrame(rows).to_csv('/app/data/structure_sequence_identity.tsv',sep='\t',index=False)
