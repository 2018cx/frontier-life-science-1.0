#!/usr/bin/env python3
"""Cross-species (H1N1/H3N2/Influenza B) conservation using pairwise alignment to the H1N1 C3W5S0 N-terminal endonuclease.
We map each full-length sequence to reference via anchors, then align the 1-210 endonuclease segments (Taxonomy A and B).
Use global alignment of reference H1N1 endonuclease to each sequence body (not just equal-numbered positions).
"""
import json, collections, math
import numpy as np
from Bio import Align
A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json'))
B=json.load(open('/app/analysis/data/uniprot_pa_B_all.json'))
def is_full(r): return len(r['Sequence'])>=650 and set(r['Sequence'])<=set('ACDEFGHIKLMNPQRSTVWY') and r['Sequence'].count('X')<=1
def dupes(rows, want_B=False):
 d={}
 for r in rows:
  if not is_full(r): continue
  if 'PA-X' in r['Protein names'] or 'PAX' in r['Entry Name']: continue
  d[r['Sequence']]=r
 return d
Aseqs=dupes(A); Bseqs=dupes(B)
refA=next(r for r in A if r['Entry']=='C3W5S0')['Sequence'][:210]
refB=next(r for r in B if r['Entry']=='Q5V8Z9')['Sequence'][:210]
# Directly compare endonuclease regions using a strong local alignment (Smith-Waterman).
# This avoids forcing the non-homologous C-terminal polymerase region into the alignment.
al=Align.PairwiseAligner()
al.mode='local'; al.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
al.open_gap_score=-11; al.extend_gap_score=-1; al.target_end_gap_score=-1; al.query_end_gap_score=-1
def get_aligned_to_ref(ref, seqs, maxlen=230):
 # Align the homologous endonuclease domain using local alignment, then map global ref positions.
 aligned={}
 for seq in seqs:
  a=al.align(ref,seq)[0]
  start_ref=int(a.coordinates[0][0]); end_ref=int(a.coordinates[0][-1])
  start_seq=int(a.coordinates[1][0]); end_seq=int(a.coordinates[1][-1])
  rsub=ref[start_ref:end_ref]; ssub=seq[start_seq:end_seq]
  ag=Align.PairwiseAligner(); ag.mode='global'; ag.substitution_matrix=al.substitution_matrix
  ag.open_gap_score=-11; ag.extend_gap_score=-1; ag.target_end_gap_score=-1; ag.query_end_gap_score=-1
  aa=ag.align(rsub,ssub)[0]
  # Sequence of aligned reference and target strings; skip gaps while tracking target indices
  rstr=str(aa[0]); sstr=str(aa[1])
  rb_idx=-1; sb_idx=-1; mp={}
  for x,y in zip(rstr,sstr):
   if x!='-': rb_idx+=1
   if y!='-': sb_idx+=1
   if rb_idx>=0:
    mp[start_ref+rb_idx]=(ssub[sb_idx] if x!='-' and y!='-' else '-')
  aligned[seq]=mp
 return aligned
# Group all A sequences (full-length) and B sequences
gA=collections.defaultdict(list); groupsA=[]
for seq,r in Aseqs.items():
 org=r['Organism']
 if 'H1N1' in org: gA['A_H1N1'].append(seq)
 elif 'H3N2' in org: gA['A_H3N2'].append(seq)
 else: gA['A_other'].append(seq)
 gA['A_all'].append(seq)
allA=[seq for g in ['A_H1N1','A_H3N2','A_other'] for seq in gA[g]]
# Rerun alignment once per unique sequence, aggregate
alignedA={}; alignedB={}
alignedA.update(get_aligned_to_ref(refA, set(allA), 230))
alignedB.update(get_aligned_to_ref(refB, set(Bseqs), 230))
# Note: B ref is itself about 205 aa; use first 230.
print('aligned A',len(alignedA),'B',len(alignedB),'refA len',len(refA),'refB len',len(refB))
# site stats over ref coordinates, ignoring gaps; reference positions 1-based
def stats(maps, pos):
 c=collections.Counter(m[pos-1] for m in maps.values() if pos-1 in m and m[pos-1]!='-')
 n=sum(c.values()); p=[v/n for v in c.values()] if n else []
 H=float(-sum(x*math.log2(x) for x in p)) if n else None
 return n,dict(c),H
mapsA=alignedA
mapsH1={s:alignedA[s] for s in gA['A_H1N1']}
mapsH3={s:alignedA[s] for s in gA['A_H3N2']}
mapsAo={s:alignedA[s] for s in gA['A_other']}
# For lineage comparison, use the anchor-based colinear mapping for A (variable loop/indel coordinates are accurate),
# and for B use the colinear anchor mapping to Q5V8Z9. The alignedA/alignedB are retained for structure-aware identity checks.

# Exact 8-mer anchor maps to reference coordinates (co-linear body) for lineage_stats.
def kmer_map(refseq, seq):
    K=8; d=collections.defaultdict(list)
    for i in range(len(refseq)-K+1): d[refseq[i:i+K]].append(i)
    pairs=[]
    for j in range(len(seq)-K+1):
        for i in d.get(seq[j:j+K],[]): pairs.append((j,i))
    if not pairs:return {}
    off=collections.Counter(i-j for j,i in pairs).most_common(1)[0][0]
    # pick one best monotonic anchor per reference position
    best={}
    for j,i in pairs:
        if abs((i-j)-off)<=8:
            if i not in best or abs((i-j)-off)<abs((i-j)-off): best[i]=j
    mp={}
    for i,j in best.items():
        for t in range(K): mp[i+t]=seq[j+t]
    return mp
anchor_mapped={g:{s:kmer_map(refA if g!='B' else refB, s) for s in seqs} for g,seqs in [('A_all',gA['A_all']),('A_H1N1',gA['A_H1N1']),('A_H3N2',gA['A_H3N2']),('A_other',gA['A_other']),('B',list(Bseqs))]}

lineage_groups={g:{s:mp for s,mp in v.items() if len(mp)>=180} for g,v in anchor_mapped.items()}
# Region distribution: N-term endonuclease residues: A 1-198, B 1-205 approx
pocketA=[10,12,13,20,21,24,26,34,37,38,41,43,46,49,50,78,80,108,119,120,130,134]
# Ref B pocket positions refined from 6FS8 coordinate contacts: 20,21,24,26,34,37,38,41,81,85,109,120,121,122,131,135 (slightly different numbering vs Q5V8Z9? DBREF says 1=1, and 6FS8 contact list shows 20 T; B ref seq 20=T yes)
pocketB=[20,21,24,26,34,37,38,41,81,85,109,120,121,122,131,135]
# Use lineage-specific reference numbering for conservation within A and within B.
print('Pocket conservation within lineage groups (reference numbering H1N1 C3W5S0 for A; B Q5V8Z9 for B):')
A_groups={g:lineage_groups[g] for g in ['A_all','A_H1N1','A_H3N2','A_other']}
B_groups={'B':lineage_groups['B']}
for pos in pocketA:
    vals={g:stats(m,pos) for g,m in A_groups.items()}
    print('A',pos,refA[pos-1],{g:(vals[g][1],round(vals[g][2],3) if vals[g][2] is not None else None) for g in A_groups})
print('Influenza B pocket:')
for pos in pocketB:
    vals={g:stats(m,pos) for g,m in B_groups.items()}
    print('B',pos,refB[pos-1],{g:(vals[g][1],round(vals[g][2],3) if vals[g][2] is not None else None) for g in B_groups})
# Compare A vs B homologous pocket positions: derive from refA-refB alignment pairs and find pairs that include pocket positions.
alg=Align.PairwiseAligner(); alg.mode='global'; alg.substitution_matrix=Align.substitution_matrices.load('BLOSUM62'); alg.open_gap_score=-12; alg.extend_gap_score=-2; alg.target_end_gap_score=-2; alg.query_end_gap_score=-2
alignAB=alg.align(refA[:210],refB[:210])[0]
pairs=[]; i=-1; j=-1
for x,y in zip(str(alignAB[0]),str(alignAB[1])):
    if x!='-': i+=1
    if y!='-': j+=1
    if x!='-' and y!='-': pairs.append((i+1,j+1,x,y))
print('refA-refB alignment identity over aligned paired Nterm residues',sum(1 for a,b,x,y in pairs if x==y),'/',len(pairs))
print('Paired pocket positions across A/B (1-based refs):')
for apos,bpos,x,y in pairs:
    if apos in pocketA or bpos in pocketB:
        sa,ca,Ha=stats(lineage_groups['A_all'],apos); sb,cb,Hb=stats(lineage_groups['B'],bpos)
        print((apos,refA[apos-1],'A:',ca),'<->',(bpos,refB[bpos-1],'B:',cb))
print('Catalytic motif A ref positions 41,80,108,119,120,134:')
for pos in [41,80,108,119,120,134]:
    print('A',pos,refA[pos-1],{g:(stats(m,pos)[1],round(stats(m,pos)[2],3) if stats(m,pos)[2] is not None else None) for g,m in A_groups.items()})
print('Catalytic-region B ref positions 41,81,109,120,122,135 correspond to A H41, E80, D108, D119?, I120, K134:')
for pos in [41,81,109,120,122,135]:
    print('B',pos,refB[pos-1],{g:(stats(m,pos)[1],round(stats(m,pos)[2],3) if stats(m,pos)[2] is not None else None) for g,m in B_groups.items()})
json.dump({'A_stats':{p:{g:stats(m,p)[1] for g,m in A_groups.items()} for p in range(1,len(refA)+1)},'B_stats':{p:{g:stats(m,p)[1] for g,m in B_groups.items()} for p in range(1,len(refB)+1)},'pairs':pairs,'pocketA':pocketA,'pocketB':pocketB,'refA':refA,'refB':refB},open('/app/analysis/data/aligned_conservation.json','w'))
