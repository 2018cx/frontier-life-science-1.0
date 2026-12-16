import json,re,csv
from Bio.Align import PairwiseAligner
u=json.load(open('/app/analysis/uniprot_P13569.json'))['sequence']['value']
p=json.load(open('/app/analysis/rcsb_graphql_p13569_all.json'))
aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-5; aligner.extend_gap_score=-0.5
rows=[]
for e in p['data']['entries']:
 for pe in e['polymer_entities'] or []:
  seq=(pe.get('entity_poly') or {}).get('pdbx_seq_one_letter_code_can')
  if not seq: continue
  ids=(pe.get('rcsb_polymer_entity_container_identifiers') or {}).get('uniprot_ids') or []
  if 'P13569' not in ids: continue
  seq=re.sub(r'\s+','',seq)
  al=aligner.align(u,seq)[0]
  blocks=[(int(rs),int(re_),int(qs),int(qe)) for (rs,re_),(qs,qe) in zip(*al.aligned)]
  # Determine whether reference residue 312 is aligned to a query residue, lies in a reference-only gap, or is outside construct.
  pos=311
  state='outside_construct'; qpos=None; qaa=None
  for rs,re_,qs,qe in blocks:
   if rs<=pos<re_:
    state='aligned'; qpos=qs+(pos-rs)+1; qaa=seq[qs+(pos-rs)]; break
  # gap if between two blocks or terminal after beginning; only call gap when construct has sequence on both sides for internal gap
  for (r1,e1,q1,e2),(r2,e2,q2,e2_) in zip(blocks[:-1],blocks[1:]):
   if e1<=pos<r2:
    state='reference_gap_internal'; break
  info=pe.get('rcsb_polymer_entity') or {}
  rows.append({'entry':e['rcsb_id'],'entity':pe['rcsb_id'],'seq_length':len(seq),'ref312_state':state,'query_position':qpos,'query_aa':qaa,
               'mutation_metadata':info.get('pdbx_mutation'),'details':info.get('details')})
with open('/app/analysis/pdb_f312_audit.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
from collections import Counter
print('entries',len(p['data']['entries']),'polymer entities',len(rows))
print(Counter(r['ref312_state'] for r in rows))
for r in rows:
 if r['ref312_state']!='outside_construct': print(r)
