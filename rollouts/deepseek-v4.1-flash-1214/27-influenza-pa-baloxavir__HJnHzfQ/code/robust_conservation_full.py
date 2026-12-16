#!/usr/bin/env python3
"""Align full-length Influenza A and B PA sequences to their endonuclease references and count all residues,
including mismatches, at catalytic and ligand-contact positions. Gaps are retained as '-'.
"""
import json, collections, math
import numpy as np
from Bio import Align

A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json'))
B=json.load(open('/app/analysis/data/uniprot_pa_B_all.json'))
def full(r):
    s=r['Sequence']
    return (len(s)>=690 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY') and s.count('X')<=1
            and 'PA-X' not in r['Protein names'] and 'PAX' not in r['Entry Name'])
def unique(rows):
    d={}
    for r in sorted([r for r in rows if full(r)],key=lambda r:0 if r['Reviewed']=='reviewed' else 1):
        d.setdefault(r['Sequence'],r)
    return list(d.values())
refA=next(r['Sequence'] for r in A if r['Entry']=='C3W5S0')
refB=next(r['Sequence'] for r in B if r['Entry']=='Q5V8Z9')

def map_via_alignment(ref_end, query):
    # Use query's N-terminal segment of endonuclease size. Full-length PA has the endonuclease at the N terminus.
    qseg=query[:len(ref_end)]
    gl=Align.PairwiseAligner(); gl.mode='global'
    gl.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
    gl.open_gap_score=-11; gl.extend_gap_score=-1; gl.target_end_gap_score=-1; gl.query_end_gap_score=-1
    g=gl.align(ref_end,qseg)[0]
    rr=str(g[0]); qq=str(g[1]); ri=-1; qi=-1; mp={}
    for x,y in zip(rr,qq):
        if x!='-': ri+=1
        if y!='-': qi+=1
        if x!='-': mp[ri]=qseg[qi] if y!='-' else '-'
    return mp

def stats(maps,p):
    c=collections.Counter(m.get(p,'-') for m in maps)
    n=sum(c.values()); probs=[v/n for v in c.values()] if n else []
    H=float(-sum(x*math.log2(x) for x in probs)) if n else None
    return {'n':n,'counts':dict(c),'entropy_bits':H}

# Validate mapping on sequences with known substitutions
for label,rows,ref,pos in [('A',unique(A),refA,38),('A36',unique(A),refA,36),('B',unique(B),refB,38)]:
    found=[]
    for r in rows:
        m=map_via_alignment(ref[:210],r['Sequence'])
        aa=m.get(pos-1,'-')
        if aa not in ('I','A') if pos in (36,38) else False:
            found.append((r['Entry'],aa))
    print('mapping_check',label,'pos',pos,'noncanonical_count',len(found),found[:8])

AS=unique(A); BS=unique(B)
print('unique_full_length A',len(AS),'B',len(BS))
# Map all separately; alignment to 210-aa endonuclease is fast enough
mapsA=[map_via_alignment(refA[:210],r['Sequence']) for r in AS]
mapsB=[map_via_alignment(refB[:210],r['Sequence']) for r in BS]
# Because the query alignment may fail if an accidental high-scoring shifted repeat occurs, verify coverage
print('median_endonuclease_positions_mapped A',int(np.median([len(m) for m in mapsA])),'B',int(np.median([len(m) for m in mapsB])))

sitesA=[10,12,13,20,21,24,26,34,36,37,38,41,43,46,49,50,78,80,81,84,85,108,109,119,120,121,122,130,131,134,135]
sitesB=[10,12,13,20,21,24,26,34,36,37,38,41,43,46,49,50,79,81,85,109,120,121,122,131,135]
resA={};resB={}
for p in sitesA:
    resA[p]=stats(mapsA,p-1)
    print('A',p,refA[p-1],resA[p])
for p in sitesB:
    resB[p]=stats(mapsB,p-1)
    print('B',p,refB[p-1],resB[p])

# Mean entropies along the mapped endonuclease domain (positions where depth >= 25)
for label,maps in [('A',mapsA),('B',mapsB)]:
    ent=[]
    for p in range(0,200):
        z=stats(maps,p)
        if z['n']>=25: ent.append(z['entropy_bits'])
    print('MEAN_ENTROPY_0_199',label,round(float(np.mean(ent)),4),'median',round(float(np.median(ent)),4))
# cross-lineage alignment stats on reference endonucleases
gl=Align.PairwiseAligner(); gl.mode='global'; gl.substitution_matrix=Align.substitution_matrices.load('BLOSUM62'); gl.open_gap_score=-12; gl.extend_gap_score=-2; gl.target_end_gap_score=-2; gl.query_end_gap_score=-2
ab=gl.align(refA[:210],refB[:210])[0]
pa=[]; ia=ib=-1
for x,y in zip(str(ab[0]),str(ab[1])):
    if x!='-': ia+=1
    if y!='-': ib+=1
    if x!='-' and y!='-': pa.append((ia+1,ib+1,x,y))
print('AB_reference_identity',sum(x==y for a,b,x,y in pa),'/',len(pa),round(sum(x==y for a,b,x,y in pa)/len(pa),4))
pocketA={20,21,24,26,34,37,38,41,43,46,49,50,78,80,108,119,120,121,130,134}
pocketB={20,21,24,26,34,37,38,41,81,85,109,120,121,122,131,135}
sel=[(a,b,x,y) for a,b,x,y in pa if a in pocketA or b in pocketB]
print('AB_pocket_identity',sum(x==y for a,b,x,y in sel),'/',len(sel),'mismatches',[(a,b,x,y) for a,b,x,y in sel if x!=y])
json.dump({'A':resA,'B':resB,'AB_identity':[sum(x==y for a,b,x,y in pa),len(pa)],'AB_pocket':sel},open('/app/analysis/data/robust_conservation_full.json','w'),indent=2)
