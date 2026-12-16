#!/usr/bin/env python3
"""Alignment-based variant counts for deterministic NCBI PA sequence sample."""
import json,collections
from Bio import Align
def mapv(ref,query):
    qseg=query[:len(ref)]
    g=Align.PairwiseAligner(); g.mode='global'
    g.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
    g.open_gap_score=-11; g.extend_gap_score=-1; g.target_end_gap_score=-1; g.query_end_gap_score=-1
    a=g.align(ref,qseg)[0]; rr=str(a[0]); qq=str(a[1]); ri=qi=-1; mp={}
    for x,y in zip(rr,qq):
        if x!='-': ri+=1
        if y!='-': qi+=1
        if x!='-': mp[ri]=qseg[qi] if y!='-' else '-'
    return mp
A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json')); B=json.load(open('/app/analysis/data/uniprot_pa_B_all.json'))
refs={'H1N1':next(r['Sequence'] for r in A if r['Entry']=='C3W5S0')[:210],
      'H3N2':next(r['Sequence'] for r in A if r['Entry']=='Q30NP4')[:210],
      'BV':next(r['Sequence'] for r in B if r['Entry']=='Q5V8Z9')[:210]}
pocket=[20,21,24,26,34,37,38,41,80,81,108,109,119,120,121,122,130,131,134,135]
for lab in ['H1N1','H3N2','BV']:
    D=json.load(open(f'/app/analysis/data/ncbi_pa_{lab}_sample.json')); ref=refs[lab]
    cs=collections.Counter(); depths=collections.Counter(); diffs=[]
    for seq in D['sequences']:
        m=mapv(ref,seq); diffs.append(sum(m.get(i,'-')!=ref[i] for i in range(200)))
        for i in range(200):
            if i in m:
                depths[i+1]+=1
                if m[i]!=ref[i]: cs[i+1]+=1
    print(lab,'unique_full_length',len(D['sequences']),'total_hits_in_query',D['total_hits'],
          'nterm_diff_median',sorted(diffs)[len(diffs)//2],'variable_positions',len([p for p in cs if cs[p]>0]),
          'top_variants',[(p,ref[p-1],cs[p],depths[p]) for p in sorted(cs,key=lambda p:-cs[p])[:10]],
          'pocket_nonref',[(p,ref[p-1],cs[p],depths[p]) for p in pocket if cs[p]>0])
