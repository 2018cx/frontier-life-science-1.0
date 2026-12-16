"""Direct detection of BCR::ABL1 fusion transcripts in raw K-562 RNA-seq reads (ENCODE ENCFF140RYL, first 400 MB of the
gz stream). Alignment-free: any read that crosses a fusion junction with >=12 bp on each side must contain the exact
24-mer straddling the boundary. Boundary 24-mers are built in silico from Ensembl cDNA models for
(junction) every BCR exon end -> ABL1 exon 2 start, plus the reciprocal orientation and two sham controls.
Normalisers: 24-mers wholly inside BCR exon 14 and inside ABL1 exon 2."""
import json, zlib, re, collections, ahocorasick, random, sys
INFILE=sys.argv[1]; TAG=sys.argv[2]
E='/app/data/raw/ensembl/'
bcr=json.load(open(E+'ENST00000305877.cdna.json')); abl=json.load(open(E+'ENST00000318560.cdna.json'))
ex=json.load(open(E+'exon_structures.json'))
bcrex=ex['ENST00000305877']['exons_cum']; ablex=ex['ENST00000318560']['exons_cum']
comp=str.maketrans('ACGTN','TGCAN')
rc=lambda s: s.translate(comp)[::-1]
pats={}   # name -> 24mer (forward)
def add(name, seq24):
    pats[name]=seq24; pats[name+'|rc']=rc(seq24)
abl_e2=abl[ablex[0][4]:ablex[0][4]+ablex[1][3]]          # ABL1 exon 2 (first coding exon of ABL1-201)
for i,(eid,s,e,L,end) in enumerate(bcrex, start=1):
    bcr_ex=bcr[end-L:end]
    add(f'BCRex{i}::ABL1ex2', bcr_ex[-12:]+abl_e2[:12])
# reciprocal (ABL1 exon 2 5' end -> BCR exon), i.e. reads from a der(9)-type transcript
for i in (13,14,1):
    eid,s,e,L,end=bcrex[i-1]; bcr_ex=bcr[end-L:end]
    add(f'ABL1ex2donor::BCRex{i}', abl_e2[:12]+bcr_ex[:12])
    add(f'REV_ABL1ex2::BCRex{i}', abl_e2[-12:]+bcr_ex[:12])
# sham controls: BCR exon 14 -> ABL1 exon 3 (wrong acceptor), BCR exon 14 -> ABL1 exon 2 with 2-bp deletion at junction
eid,s,e,L,end=bcrex[13]; b14=bcr[end-L:end]
abl_e3=abl[ablex[1][4]:ablex[1][4]+ablex[2][3]]
add('SHAM_BCRex14::ABL1ex3', b14[-12:]+abl_e3[:12])
add('SHAM_BCRex14_d2::ABL1ex2', b14[-14:-2]+abl_e2[:12])
# normalisers: internal 24-mers
add('WT_BCRex14_internal', b14[40:64]); add('WT_ABL1ex2_internal', abl_e2[60:84])
A=ahocorasick.Automaton()
for k,v in pats.items(): A.add_word(v, (k, v))
A.make_automaton()
hits=collections.Counter(); nread=0; nbp=0; examples=collections.defaultdict(list)
d=zlib.decompressobj(16+zlib.MAX_WBITS)
buf=b''; leftover=b''
with open(INFILE,'rb') as f:
    while True:
        c=f.read(16<<20)
        if not c: break
        try: data=d.decompress(c)
        except zlib.error as ex: break
        if not data: continue
        lines=(leftover+data).split(b'\n')
        ncomplete=len(lines)-1-(len(lines)-1)%4   # complete 4-line records only; keep the tail for the next chunk
        leftover=b'\n'.join(lines[ncomplete:]); lines=lines[:ncomplete]
        for i in range(0,len(lines)-3,4):
            seq=lines[i+1].decode('ascii','ignore').upper()
            if lines[i][0:1]==b'@' and lines[i+2][0:1]==b'+':
                nread+=1; nbp+=len(seq)
                for _, (k,v) in A.iter(seq):
                    hits[k]+=1
                    if len(examples[k])<3: examples[k].append(seq)
print('reads parsed:', nread, 'bases:', nbp)
print('length distribution:', collections.Counter(len(s) for s in [examples[h][0] for h in examples]).most_common(3))
json.dump({'n_reads':nread,'n_bases':nbp,'hits':dict(hits),'patterns':pats,'examples':dict(examples)},
          open(f'/app/analysis/tables/fusion_junction_hits_{TAG}.json','w'), indent=1)
print('\nname  forward_reads  rc_reads')
for k in sorted(hits):
    if k.endswith('|rc'): continue
    print(f'{k:34s} {hits[k]:6d} {hits[k+"|rc"]:6d}')
print('\nunhit junctions:', [k for k in pats if not k.endswith('|rc') and k not in hits])
