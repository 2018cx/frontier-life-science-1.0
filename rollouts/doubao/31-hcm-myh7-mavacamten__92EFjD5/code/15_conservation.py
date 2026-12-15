from Bio import SeqIO, Align
import numpy as np, json
def load(p): return str(next(SeqIO.parse(p,"fasta")).seq)
hum=load("/app/data/uniprot/P12883.fasta")
family={"MYH7 (beta-cardiac)":"P12883","MYH6 (alpha-cardiac)":"P13533","MYH1 (IIx skeletal)":"P12882",
"MYH2 (IIa skeletal)":"Q9UKX2","MYH3 (embryonic)":"P11055","MYH4 (IIb skeletal)":"Q9Y623",
"MYH9 (nonmuscle IIA)":"P35579","MYH10 (nonmuscle IIB)":"P35580","MYH11 (smooth muscle)":"P35749"}
al=Align.PairwiseAligner(); al.mode="global"; al.match_score=2; al.mismatch_score=-3
al.open_gap_score=-10; al.extend_gap_score=-1
pocket=sorted(set([120,163,164,167,168,170,666,710,711,712,713,721,722,770,774]))
hbond=[168,711,712]
rows=[]
for name,acc in family.items():
    seq=load(f"/app/data/uniprot/{acc}.fasta")
    a=al.align(hum,seq)[0]; hblocks,sblocks=a.aligned
    h2s={}
    for (hs,he),(ss,se) in zip(hblocks,sblocks):
        for k in range(he-hs): h2s[hs+k+1]=ss+k+1
    motor_i=[i for i in range(85,779) if i in h2s]
    motor_id=sum(hum[i-1]==seq[h2s[i]-1] for i in motor_i)/len(motor_i)
    pk=[i for i in pocket if i in h2s]
    pocket_id=sum(hum[i-1]==seq[h2s[i]-1] for i in pk)/len(pk)
    hb=[(i,hum[i-1],seq[h2s[i]-1]) for i in hbond]
    rows.append((name,len(seq),motor_id,pocket_id,hb))
print(f"{'gene':24}{'len':>5}{'motor id':>10}{'pocket id':>11}  H-bond triad (168/711/712)")
for name,L,mi,pi,hb in rows:
    triad=" ".join(f"{w}{'=' if w==x else '>'+x}" for _,w,x in hb)
    print(f"{name:24}{L:>5}{mi:>10.3f}{pi:>11.3f}  {triad}")
# per-pocket residue conservation across family
print("\nper-residue pocket conservation (9 myosins):")
for i in pocket:
    vals=[]
    for name,acc in family.items():
        seq=load(f"/app/data/uniprot/{acc}.fasta")
        a=al.align(hum,seq)[0]; hb_,sb_=a.aligned; h2s={}
        for (hs,he),(ss,se) in zip(hb_,sb_):
            for k in range(he-hs): h2s[hs+k+1]=ss+k+1
        vals.append(seq[h2s[i]-1] if i in h2s else "-")
    print(f"  {hum[i-1]}{i:>4}: {''.join(vals)} {'INVARIANT' if len(set(vals))==1 else ''}")
