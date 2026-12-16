#!/usr/bin/env python3
"""Conservation and pocket composition across public UniProt PA sequences.
- Keys sequences to the H1N1 reference C3W5S0 (positions 1..716) by exact k-mer anchor matching.
- Filters to mature full-length PA proteins (>=650 aa; excludes PA-X/truncated fragments).
- Computes Shannon entropy and per-site amino-acid counts for biological groups:
  Influenza A all, H1N1, H3N2, other A, Influenza B; and all combined with mapping keys.
Writes per-residue measures and per-site alignment presence/amino acid distributions.
"""
import json, os, collections, math, csv
import numpy as np

# Load UniProt sequences
A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json'))
B=json.load(open('/app/analysis/data/uniprot_pa_B_all.json'))
ref=next(r for r in A if r['Entry']=='C3W5S0')
refseq=ref['Sequence']

# Build sets of sequences by subtype/virus group
def subtype(org):
    if 'H1N1' in org: return 'A_H1N1'
    if 'H3N2' in org: return 'A_H3N2'
    return 'A_other'
def is_full(r):
    seq=r['Sequence']
    return len(seq)>=650 and set(seq) <= set('ACDEFGHIKLMNPQRSTVWY') and seq.count('X')<=1
# Deduplicate exact sequences within each group and overall; retain reviewed preferentially
bygroup=collections.defaultdict(dict)
for r in A:
    if 'PA-X' in r['Protein names'] or 'PAX' in r['Entry Name']: continue
    if not is_full(r): continue
    g=subtype(r['Organism']); bygroup[g][r['Sequence']]=r
for r in B:
    if not is_full(r): continue
    bygroup['B'][r['Sequence']]=r
# all A and all combined
for r in A:
    if 'PA-X' in r['Protein names'] or 'PAX' in r['Entry Name']: continue
    if not is_full(r): continue
    bygroup['A_all'][r['Sequence']]=r
for g in list(bygroup):
    if g=='B': continue
    if g=='A_all': bygroup['all'].update(bygroup[g])
    else: bygroup['all'].update(bygroup[g])
bygroup['all'].update(bygroup['B'])
print('unique full-length PA sequences by group:', {g:len(bygroup[g]) for g in ['A_all','A_H1N1','A_H3N2','A_other','B','all']})

# Map any sequence to reference positions using anchors from 8-aa k-mers from ref. Most PA are co-linear; account for indels and N/C extensions.
from collections import defaultdict
ref_k=defaultdict(list)
K=8
for i in range(len(refseq)-K+1): ref_k[refseq[i:i+K]].append(i)
def map_positions(seq):
    # Support sequences that start with MET vs not, etc. Find all exact anchor pairs and estimate simple global offset then allow indels via monotonic walk.
    # Use matching exact k-kmers to create anchor pairs (query index -> ref index); choose collinear chain by dynamic programming longest nondecreasing path with offset consistency.
    pairs=[]
    for j in range(len(seq)-K+1):
        for i in ref_k.get(seq[j:j+K],[]): pairs.append((j,i))
    if not pairs: return {},0
    # retain most common offset +/- 5 as main body; report all otherwise
    offs=collections.Counter(i-j for j,i in pairs)
    off,n=offs.most_common(1)[0]
    # positions with simple offset in candidate window
    mp={}
    for j,i in pairs:
        if abs((i-j)-off)<=8:
            for t in range(K): mp[j+t]=i+t
    return mp,off
mapped={}
for g in bygroup:
    mapped[g]={}
    for seq,r in bygroup[g].items():
        mp,off=map_positions(seq)
        if len(mp)>=180: mapped[g][seq]=(mp,off)
    print(g,'mapped',len(mapped[g]),'of',len(bygroup[g]))

# Pocket positions from coords:
# H1N1: 10,12,13,20,21,24,26,34,37,38,41,43,46,49,50,78,80,108,119,120,121,130,134 (merge 8T5W secondary and canonical)
# Influenza B reference positions based 6FS8: use UniProt Q5V8Z9 direct 1-based (PDB DBREF says 1=1), compatible coords 20,21,24,26,34,37,38,41,81,85,109,120,121,122,131,135
pocket_A=[10,12,13,20,21,24,26,34,37,38,41,43,46,49,50,78,80,108,119,120,121,130,134]
pocket_B=[20,21,24,26,34,37,38,41,81,85,109,120,121,122,131,135]
# Add catalytic core (H41/E80/D108/E119/H? plus I120, K134) via sequence hallmark
# Generate entropy over mapped sequences at positions for each group; B aligned to its own reference Q5V8Z9 coordinates via mapping
refB=next(r for r in B if r['Entry']=='Q5V8Z9')
refBseq=refB['Sequence']
# rebuild B mapping to refB for position labels
def mkrefmap(refs):
    d=defaultdict(list)
    for i in range(len(refs)-K+1): d[refs[i:i+K]].append(i)
    return d
refB_k=mkrefmap(refBseq)
def map_to(refk,refseq,seq):
    pairs=[]
    for j in range(len(seq)-K+1):
        for i in refk.get(seq[j:j+K],[]): pairs.append((j,i))
    if not pairs:return {},0,len(pairs)
    offs=collections.Counter(i-j for j,i in pairs); off,n=offs.most_common(1)[0]
    mp={}
    for j,i in pairs:
        if abs((i-j)-off)<=8:
            for t in range(K): mp[j+t]=i+t
    return mp,off,len(pairs)
# group B mapped to refB
B_mapped={}
for seq in bygroup['B']:
    mp,off,n=map_to(refB_k,refBseq,seq)
    if len(mp)>=180: B_mapped[seq]=mp
print('B mapped to refB',len(B_mapped),'of',len(bygroup['B']))

# Site distributions
def site_stats(seqmap, pos):
    counts=collections.Counter(); depth=0
    for seq,mp in seqmap.items():
        j=mp.get(pos-1)  # positions are 1-based
        if j is not None and 0<=j<len(seq):
            aa=seq[j]; counts[aa]+=1; depth+=1
    probs=np.array([c/depth for c in counts.values()]) if depth else np.array([])
    ent=float(-sum(p*math.log2(p) for p in probs)) if depth else None
    # normalized entropy relative log2(20) and effective major fraction
    major=counts.most_common(1)[0] if counts else (None,0)
    return dict(depth=depth,counts=dict(counts),entropy=ent,major=major)

results={'groups':{g:len(v) for g,v in bygroup.items()},'positions':{}}
for pos in range(1,717):
    entry={}
    for g in ['A_all','A_H1N1','A_H3N2','A_other']:
        seqmap={seq:mp for seq,(mp,off) in mapped[g].items()}
        entry[g]=site_stats(seqmap,pos)
    entry['B']=site_stats(B_mapped,pos)
    entry['all']=site_stats({**{seq:mp for seq,(mp,off) in mapped['A_all'].items()},**B_mapped},pos)
    results['positions'][pos]=entry

with open('/app/analysis/data/conservation_sites.json','w') as f: json.dump(results,f)
# CSV compact
with open('/app/analysis/outputs/conservation_sites.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['position','group','depth','entropy','major_aa','major_fraction','aa_counts'])
    for pos in range(1,717):
        for g in ['A_all','A_H1N1','A_H3N2','A_other','B','all']:
            s=results['positions'][pos][g]; depth=s['depth']; major=s['major']
            w.writerow([pos,g,depth,s['entropy'],major[0],round(major[1]/depth,4) if depth else '',json.dumps(s['counts'],sort_keys=True)])
# print pocket residues and conservation across all viruses
print('\nPocket conservation (1-based UniProt positions):')
for label,positions in [('A (C3W5S0)',pocket_A),('B (Q5V8Z9)',pocket_B)]:
    print('\n',label)
    for pos in positions:
        if label.startswith('A'):
            aa=refseq[pos-1]; s=results['positions'][pos]
            a=s['A_all']; b=s['B']; allx=s['all']; h3=s['A_H3N2']; h1=s['A_H1N1']
        else:
            aa=refBseq[pos-1]
            # B distribution from B_mapped; A comparative homolog is offset by ~1 after pos40, handled in raw pos not aligned.
            b=results['positions'][pos]['B']; a=results['positions'][pos]['A_all']; allx=results['positions'][pos]['all']; h3=results['positions'][pos]['A_H3N2']; h1=results['positions'][pos]['A_H1N1']
        print(f'{aa}{pos}: A={a["counts"]} H1={h1["counts"]} H3={h3["counts"]} | B={b["counts"]}')

# Global conservation stats for groups
print('\nGlobal exact conserved positions (>=99% sequences with same residue; depth>=30):')
for g in ['A_all','A_H1N1','A_H3N2','A_other','B','all']:
    n=0; tot=0
    for pos in range(1,717):
        s=results['positions'][pos][g]
        if s['depth']>=30:
            tot+=1
            if s['major'][1]/s['depth'] >= 0.99: n+=1
    print(g,n,'/',tot,'=',round(n/tot,4))
# pairwise site identity A vs B at homologs: simple alignment of refseq and refB via Biopython
from Bio import Align
al=Align.PairwiseAligner(); al.mode='global'; al.open_gap_score=-5; al.extend_gap_score=-1; al.match_score=2; al.mismatch_score=-1
align=al.align(refseq[:210],refBseq[:210])[0]
# aligned strings
def align_strings(a,b): return a,b
sA=str(align[0]); sB=str(align[1]); ident=[i for i,(x,y) in enumerate(zip(sA,sB)) if x==y and x!='-' and y!='-']; print('N-term 1-210 refs alignment identity',len(ident),'/',min(len(refseq[:210]),len(refBseq[:210])),'=',round(len(ident)/min(len(refseq[:210]),len(refBseq[:210])),3));
open('/app/analysis/outputs/h1n1_fluB_nterm_alignment.txt','w').write(str(align))
