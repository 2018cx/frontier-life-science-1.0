import json, warnings
warnings.filterwarnings("ignore")
from Bio import Align, SeqIO
import numpy as np

def seq(p):
    return str(SeqIO.read(p,"fasta").seq)
hum=seq("data/Q99814_human_EPAS1.fasta")
mus=seq("data/P97481_mouse_Epas1.fasta")

al=Align.PairwiseAligner()
al.mode="global"; al.match_score=1; al.mismatch_score=0; al.open_gap_score=-10; al.extend_gap_score=-0.5
a=al.align(mus, hum)[0]
mseq, hseq = a.aligned
# build gapped strings
mg, hg = a[0], a[1]
assert len(mg)==len(hg)
# map human index -> mouse index and vice versa
h2m, m2h = {}, {}
mi=hi=0
for x,y in zip(mg,hg):
    if x!="-" and y!="-": h2m[hi]=mi; m2h[mi]=hi
    if x!="-": mi+=1
    if y!="-": hi+=1
ident=sum(1 for x,y in zip(mg,hg) if x==y and x!="-")
print(f"global alignment: human {len(hum)} aa, mouse {len(mus)} aa; identity {ident}/{len(hum)} = {ident/len(hum):.4f}")

# human PAS-B window: use structure contacts range 244-341; report identity 235-350
for lo,hi in [(235,350),(240,345),(244,341)]:
    pairs=[(hum[h], mus[h2m[h]]) for h in range(lo-1,hi) if h in h2m]
    idn=sum(1 for x,y in pairs if x==y)
    print(f"human {lo}-{hi}: identity {idn}/{len(pairs)} = {idn/len(pairs):.3f}")

# contacts from human 5TBM (author numbering = human numbering to be verified separately)
contacts=[244,246,248,252,254,277,280,281,289,292,293,296,302,304,307,309,321,323,337,339,341]
print("\nhuman pocket residue -> mouse aligned residue (1-based UniProt):")
same=0
for h in contacts:
    m=h2m[h-1]+1
    ok = hum[h-1]==mus[m-1]
    same+=ok
    print(f"  H {hum[h-1]}{h}  ->  M {mus[m-1]}{m}  {'identical' if ok else 'DIFFERS'}")
print(f"pocket conservation: {same}/{len(contacts)} identical")

# map PDB entity sequences
gql=json.load(open("data/graphql_entries.json"))["data"]
def entity_seq(pid, uniprot):
    for k,v in gql.items():
        if v and v["rcsb_id"]==pid:
            for pe in v["polymer_entities"]:
                refs=[r["database_accession"] for r in pe["rcsb_polymer_entity_container_identifiers"].get("reference_sequence_identifiers",[]) or []]
                if uniprot in refs:
                    return pe["entity_poly"]["pdbx_seq_one_letter_code_can"], pe["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]
belz=json.load(open("data/belz_entries_meta.json"))["data"]["a"]
for pe in belz["polymer_entities"]:
    if "P97481" in [r["database_accession"] for r in pe["rcsb_polymer_entity_container_identifiers"]["reference_sequence_identifiers"]]:
        mouse_construct=pe["entity_poly"]["pdbx_seq_one_letter_code_can"]
        mouse_chains=pe["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]

def local_align(construct, full, label):
    pa=Align.PairwiseAligner(); pa.mode="local"; pa.match_score=2; pa.mismatch_score=-1; pa.open_gap_score=-8; pa.extend_gap_score=-0.5
    best=pa.align(full, construct)[0]
    # aligned blocks on full sequence
    blocks=best.aligned[0]
    lo=blocks[0][0]+1; hi=blocks[-1][1]
    print(f"{label}: construct {len(construct)} aa maps to full-length residues {lo}-{hi} (blocks {blocks.tolist()})")
    return lo,hi

h5tbm,_=entity_seq("5TBM","Q99814")
local_align(h5tbm, hum, "human 5TBM EPAS1 construct vs Q99814")
local_align(mouse_construct, mus, "mouse 7W80 Epas1 construct vs P97481")
# and map mouse construct to human
local_align(mouse_construct, hum, "mouse 7W80 construct vs HUMAN Q99814")
