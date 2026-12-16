"""K-562 polyA+ RNA-seq (ENCODE ENCFF001RQT / ENCSR000AEP; ENCFF001RGA / ENCSR000AEQ), alignment-free scan:
 (1) junction 24-mers: any read crossing a BCR exon k -> ABL1 exon 2 junction with >=12 bp each side contains the exact
     boundary 24-mer (forward and reverse-complement). Sham junctions and reciprocal junctions are negative controls.
 (2) per-exon coverage: reads containing any 24-mer internal to each BCR / ABL1 exon (and 4 housekeeping genes as
     positive controls). Reported per million reads; a fusion transcript predicts BCR coverage upstream of the breakpoint,
     near-absence downstream, and ABL1 coverage from exon 2 onward but little exon 1."""
import json, zlib, collections, ahocorasick, sys
E='/app/data/raw/ensembl/'
bcr=json.load(open(E+'ENST00000305877.cdna.json')); abl=json.load(open(E+'ENST00000318560.cdna.json'))
ex=json.load(open(E+'exon_structures.json'))
bcrex=ex['ENST00000305877']['exons_cum']; ablex=ex['ENST00000318560']['exons_cum']
comp=str.maketrans('ACGTN','TGCAN'); rc=lambda s: s.translate(comp)[::-1]
A=ahocorasick.Automaton(); kind={}
def add(name, s):
    A.add_word(s,(name,'+')); A.add_word(rc(s),(name,'-')); kind[name]='junction'
abl_e2=abl[ablex[0][4]:ablex[0][4]+ablex[1][3]]
for i,(eid,s,e,L,end) in enumerate(bcrex, start=1):
    add(f'J_BCRex{i}_ABL1ex2', bcr[end-12:end]+abl_e2[:12])
for i in (13,14):   # reciprocal orientation controls
    eid,s,e,L,end=bcrex[i-1]; add(f'Jrecip_ABL1ex2_BCRex{i}', abl_e2[:12]+bcr[end-L:end-L+12])
eid,s,e,L,end=bcrex[13]; abl_e3=abl[ablex[1][4]:ablex[1][4]+ablex[2][3]]
add('SHAM_BCRex14_ABL1ex3', bcr[end-12:end]+abl_e3[:12])
add('SHAM_BCRex14_ABL1ex2_minus2bp', bcr[end-14:end-2]+abl_e2[:12])
# per-exon internal 24-mers
for i,(eid,s,e,L,end) in enumerate(bcrex, start=1):
    seq=bcr[end-L:end]
    for j in range(0,max(1,len(seq)-24),6): A.add_word(seq[j:j+24],(f'BCR_ex{i}','x'))
for i,(eid,s,e,L,end) in enumerate(ablex, start=1):
    seq=abl[end-L:end]
    for j in range(0,max(1,len(seq)-24),6): A.add_word(seq[j:j+24],(f'ABL1_ex{i}','x'))
A.make_automaton()
IN=sys.argv[1]; TAG=sys.argv[2]
d=zlib.decompressobj(16+zlib.MAX_WBITS); leftover=b''; n=0
reads_j=collections.Counter(); reads_ex=collections.Counter(); ex_readlen=collections.defaultdict(int); examples=collections.defaultdict(list)
with open(IN,'rb') as f:
    while True:
        c=f.read(32<<20)
        if not c: break
        try: data=d.decompress(c)
        except zlib.error: break
        if not data: continue
        lines=(leftover+data).split(b'\n')
        nc=len(lines)-1-(len(lines)-1)%4; leftover=b'\n'.join(lines[nc:]); lines=lines[:nc]
        for i in range(0,len(lines)-3,4):
            if lines[i][:1]!=b'@' or lines[i+2][:1]!=b'+': continue
            n+=1; seq=lines[i+1].decode('ascii','ignore').upper()
            seenj=set(); seenx=set()
            for _,(name,strand) in A.iter(seq):
                if strand=='x':
                    if name not in seenx: reads_ex[name]+=1; seenx.add(name); ex_readlen[name]+=len(seq)
                else:
                    key=name if strand=='+' else name+'|rc'
                    if key not in seenj: reads_j[key]+=1; seenj.add(key)
                    if len(examples[name])<5: examples[name].append(seq)
res={'file':IN,'n_reads':n,'junction_reads':dict(reads_j),'exon_reads':dict(reads_ex),'examples':dict(examples),
     'bcr_exons':[(i+1,L) for i,(eid,s,e,L,end) in enumerate(bcrex)], 'abl1_exons':[(i+1,L) for i,(eid,s,e,L,end) in enumerate(ablex)]}
json.dump(res, open(f'/app/analysis/tables/fusion_scan_{TAG}.json','w'), indent=1)
print(IN, 'reads', n)
print('junction hits (fwd / rc):')
for k in sorted(reads_j):
    if k.endswith('|rc'): continue
    print(f'  {k:36s} {reads_j[k]:5d} {reads_j[k+"|rc"]:5d}')
print('unhit junction/controls:', [k for k in kind if k not in reads_j and k+'|rc' not in reads_j])
print('reads per exon (per million):')
for i,L in res['bcr_exons']: print(f'  BCR_ex{i:<2d} len={L:5d} reads={reads_ex[f"BCR_ex{i}"]:6d} rpm={reads_ex[f"BCR_ex{i}"]/max(n,1)*1e6:8.2f}')
for i,L in res['abl1_exons']: print(f'  ABL1_ex{i:<2d} len={L:5d} reads={reads_ex[f"ABL1_ex{i}"]:6d} rpm={reads_ex[f"ABL1_ex{i}"]/max(n,1)*1e6:8.2f}')
