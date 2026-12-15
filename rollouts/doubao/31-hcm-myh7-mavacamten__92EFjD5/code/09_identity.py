from Bio import SeqIO, Align
def load(p): return str(next(SeqIO.parse(p,"fasta")).seq)
hum=load("/app/data/uniprot/P12883.fasta"); bov=load("/app/data/uniprot/Q9BE39.fasta")
al=Align.PairwiseAligner(); al.mode="global"
al.match_score=2; al.mismatch_score=-3; al.open_gap_score=-10; al.extend_gap_score=-1
a=al.align(hum,bov)[0]
(hblocks,bblocks)=a.aligned
match=sum(hum[hs:he]==bov[bs:be] for (hs,he),(bs,be) in zip(hblocks,bblocks) for _ in [0]) if False else 0
match=tot=0
for (hs,he),(bs,be) in zip(hblocks,bblocks):
    seg=zip(hum[hs:he],bov[bs:be]); match+=sum(x==y for x,y in seg); tot+=he-hs
gaps=len(hum)+len(bov)-2*tot+ (len(hum)- (hblocks[-1][1]-hblocks[0][0])) - (len(hum)-(hblocks[-1][1]-hblocks[0][0]))
print(f"global: aligned={tot} identities={match} identity={match/tot:.4f}")
for name,(lo,hi) in {"motor 85-778":(84,778),"converter/lever 779-935":(778,935),"tail 936-1935":(935,1935)}.items():
    x,y=hum[lo:hi],bov[lo:hi]
    m=sum(i==j for i,j in zip(x,y)); print(f"{name}: len={len(x)} identity={m/len(x):.4f}")
# dump aligned coordinate mapping for residues 1..940
mapping={}
for (hs,he),(bs,be) in zip(hblocks,bblocks):
    for k in range(he-hs): mapping[int(hs+k+1)]=int(bs+k+1)
import json; json.dump(mapping,open("/app/data/uniprot/human2bovine.json","w"))
print("mapped positions:",len(mapping))
