import json,re
from Bio.Align import PairwiseAligner
u=json.load(open('/app/analysis/uniprot_P13569.json'))['sequence']['value']
p=json.load(open('/app/analysis/rcsb_graphql_p13569_all.json'))
aligner=PairwiseAligner()
aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-5; aligner.extend_gap_score=-0.5
rows=[]
for e in p['data']['entries']:
 for pe in e['polymer_entities'] or []:
  seq=(pe.get('entity_poly') or {}).get('pdbx_seq_one_letter_code_can')
  if not seq: continue
  seq=re.sub(r'\s+','',seq)
  if len(seq)<1300: continue
  al=aligner.align(u,seq)[0]
  # aligned coordinates: blocks (ref start/end, query start/end)
  ref_gaps=[]; qry_gaps=[]; mismatches=[]
  prev_r=0; prev_q=0
  for (rs,re_),(qs,qe) in zip(*al.aligned):
   rs,re_,qs,qe=map(int,(rs,re_,qs,qe))
   if rs>prev_r: ref_gaps.append((prev_r+1,rs, seq[prev_q:qs] if qs>prev_q else '-'))
   if qs>prev_q: qry_gaps.append((prev_q+1,qs,u[prev_r:rs] if rs>prev_r else '-'))
   for i,(r,q) in enumerate(zip(range(rs,re_),range(qs,qe))):
    if u[r]!=seq[q]: mismatches.append((r+1,u[r],q+1,seq[q]))
   prev_r=re_; prev_q=qe
  if prev_r<len(u): ref_gaps.append((prev_r+1,len(u)+1,seq[prev_q:]))
  if prev_q<len(seq): qry_gaps.append((prev_q+1,len(seq)+1,u[prev_r:]))
  info=pe.get('rcsb_polymer_entity') or {}
  rows.append(dict(entry=e['rcsb_id'],entity=pe['rcsb_id'],length=len(seq),mutation=info.get('pdbx_mutation'),details=info.get('details'),
                  ref_gaps=ref_gaps,qry_gaps=qry_gaps,mismatches=mismatches,context_300_320=seq[299:320] if len(seq)>=320 else None))
json.dump(rows,open('/app/analysis/pdb_cftr_sequence_comparison.json','w'),indent=1)
print('UniProt 300-320',u[299:320], 'Phe312=',u[311])
for r in rows:
 print('\n',r['entry'],r['entity'],'len',r['length'],'mutation',r['mutation'])
 print(' context 300-320',r['context_300_320'])
 print(' reference gaps (entity lacks ref)',r['ref_gaps'])
 print(' query gaps (extra entity)',r['qry_gaps'])
 print(' mismatches',r['mismatches'][:20], 'n=',len(r['mismatches']))
