import json
from Bio.Align import PairwiseAligner
ids=['6FS6','6FS7','6FS8','6FS9','7K0W','7KAF','7KBC','8T5V','8T5W']
refs={'A':'C3W5S0','B':'Q5V8Z9'}
def fasta(p):return ''.join(x.strip() for x in open(p) if not x.startswith('>'))
a=PairwiseAligner();a.mode='global';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-5;a.extend_gap_score=-1
rows=[]
for pid in ids:
 p=json.load(open(f'rcsb/metadata/{pid}_polymer_1.json'));seq=p['entity_poly']['pdbx_seq_one_letter_code_can'].replace('\n','')
 mapped=p['rcsb_polymer_entity_container_identifiers']['uniprot_ids'][0];typ='B' if pid in ('6FS8','6FS9') else 'A';acc='Q5V8Z9' if typ=='B' else 'C3W5S0';ref=fasta(f'uniprot/{acc}.fasta')
 al=a.align(ref,seq)[0];c=al.coordinates;subs=[];covered=[]
 for i in range(c.shape[1]-1):
  r0,r1=int(c[0,i]),int(c[0,i+1]);q0,q1=int(c[1,i]),int(c[1,i+1])
  if r1>r0 and q1>q0:
   for k in range(min(r1-r0,q1-q0)):
    rp=r0+k;qp=q0+k;covered.append(rp+1)
    if ref[rp]!=seq[qp]:subs.append(f'{ref[rp]}{rp+1}{seq[qp]}')
 rows.append(dict(pdb=pid,type=typ,uniprot=acc,mapped_uniprot=mapped,construct_length=len(seq),reference_covered_positions=len(set(covered)),substitutions=';'.join(subs)))
for r in rows:print(r)
open('structure_variants.tsv','w').write('pdb\ttype\tuniprot\tmapped_uniprot\tconstruct_length\treference_covered_positions\tsubstitutions\n'+'\n'.join('\t'.join(str(r[k]) for k in r) for r in rows)+'\n')
