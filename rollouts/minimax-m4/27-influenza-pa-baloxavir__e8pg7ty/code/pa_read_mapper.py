#!/usr/bin/env python3
"""Seed-and-extend pileup for influenza PA amplicon reads.
This is a transparent ungapped mapper used only for SNV frequency analysis. Exact k-mers
anchor a read to the PA reference; a local diagonal score trims adapters and rejects
non-PA reads. Overlapping paired mates are counted once per fragment."""
import gzip, sys, json, math, os
from collections import Counter, defaultdict
import numpy as np

BASES='ACGT'; BI={b:i for i,b in enumerate(BASES)}
COMP=str.maketrans('ACGTN','TGCAN')
def rc(s): return s.translate(COMP)[::-1]

def build_index(ref,k=17):
    idx=defaultdict(list)
    for i in range(len(ref)-k+1): idx[ref[i:i+k]].append(i)
    return idx

def best_segment(read,start,ref,min_len=50):
    # diagonal alignment: read[i] <-> ref[start+i]
    lo=max(0,-start); hi=min(len(read),len(ref)-start)
    if hi-lo<min_len:return None
    best=(-1,None); score=0; seg_start=lo
    matches=0; mismatches=0
    # Kadane over match=+1, mismatch=-3, with segment bookkeeping
    for i in range(lo,hi):
        m=read[i]==ref[start+i]
        val=1 if m else -3
        if score+val<=0:
            score=0; seg_start=i+1; matches=0; mismatches=0
        else:
            score+=val
            if m: matches+=1
            else: mismatches+=1
            if score>best[0]: best=(score,(seg_start,i+1,matches,mismatches))
    if best[1] is None:return None
    a,b,m,n=best[1]; L=b-a
    if L<min_len or m/L<0.90:return None
    return dict(read_start=a,read_end=b,ref_start=start+a,ref_end=start+b,matches=m,mismatches=n,identity=m/L,score=best[0])

def map_read(read,idx,ref,k=17,step=3):
    candidates=[]
    for orient,seq in (('+',read),('-',rc(read))):
        starts=Counter(); seeds=defaultdict(list)
        for i in range(0,len(seq)-k+1,step):
            for p in idx.get(seq[i:i+k],()): starts[p-i]+=1; seeds[p-i].append((i,p))
        for start,nseed in starts.most_common(4):
            seg=best_segment(seq,start,ref)
            if seg:
                seg=dict(seg);seg.update(orientation=orient,n_seeds=nseed,read=seq)
                candidates.append(seg)
    if not candidates:return None
    return max(candidates,key=lambda x:(x['score'],x['n_seeds'],x['identity']))

def read_fastq(path):
    with gzip.open(path,'rt') as f:
        while True:
            h=f.readline().rstrip('\n')
            if not h:break
            s=f.readline().rstrip('\n'); f.readline(); q=f.readline().rstrip('\n')
            yield s,q

def pileup_sample(r1,r2,ref,idx,k=17):
    n=len(ref); counts=np.zeros((n,4),dtype=np.int64); stats=Counter()
    for (s1,q1),(s2,q2) in zip(read_fastq(r1),read_fastq(r2)):
        stats['pairs']+=1
        maps=[]
        for s,q in ((s1,q1),(s2,q2)):
            m=map_read(s,idx,ref,k)
            if m:
                if m['orientation']=='-': q=q[::-1]
                maps.append((m,q)); stats['mapped_reads']+=1
        if not maps: continue
        stats['mapped_fragments']+=1
        calls={}; discordant=0
        for m,q in maps:
            for i in range(m['read_start'],m['read_end']):
                rp=m['ref_start']+(i-m['read_start']); b=s if False else None
                seq=m['read']; base=seq[i]; qual=ord(q[i])-33
                if base not in BI or qual<20: continue
                if rp in calls:
                    oldb,oldq=calls[rp]
                    if oldb==base: calls[rp]=(base,max(oldq,qual))
                    else:
                        discordant+=1
                        if oldq>qual: calls[rp]=(oldb,oldq)
                        elif qual>oldq: calls[rp]=(base,qual)
                        else: calls[rp]=None
                else: calls[rp]=(base,qual)
        stats['discordant_overlap_bases']+=discordant
        for rp,c in calls.items():
            if c is None:continue
            counts[rp,BI[c[0]]]+=1
    return counts,stats

def write_pileup(path,counts,ref):
    with open(path,'w') as f:
        f.write('pos\tref\tA\tC\tG\tT\tdepth\n')
        for i in range(len(ref)):
            c=counts[i]; f.write(f'{i+1}\t{ref[i]}\t{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}\t{int(c.sum())}\n')

if __name__=='__main__':
    ref=''.join(x.strip() for x in open(sys.argv[1]) if not x.startswith('>')).upper()
    idx=build_index(ref)
    counts,stats=pileup_sample(sys.argv[2],sys.argv[3],ref,idx)
    write_pileup(sys.argv[4],counts,ref)
    print(json.dumps(dict(stats),sort_keys=True)); print('mean_depth',float(counts.sum(1).mean()),'breadth',float((counts.sum(1)>0).mean()))
