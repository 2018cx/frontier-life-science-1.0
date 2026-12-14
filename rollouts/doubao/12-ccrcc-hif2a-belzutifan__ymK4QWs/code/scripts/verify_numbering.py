import warnings, json
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser
from Bio import SeqIO

hum=str(SeqIO.read("data/Q99814_human_EPAS1.fasta","fasta").seq)
mus=str(SeqIO.read("data/P97481_mouse_Epas1.fasta","fasta").seq)
three2one={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def chain_seq_map(pid, chid):
    m=next(MMCIFParser(QUIET=True).get_structure(pid,f"data/{pid}.cif").get_models())
    ch=m[chid]
    out={}
    for r in ch.get_residues():
        if r.id[0]==" ":
            out[r.id[1]]=three2one[r.get_resname()]
    return out

# human 5TBM chain A (EPAS1), mouse 7W80 chain B (Epas1)
hmap=chain_seq_map("5tbm","A")
mmap=chain_seq_map("7w80","B")
checks_h=[244,293,323,337,341,248]
checks_m=[244,293,323,337,341,248]
print("5TBM chain A author# vs Q99814 (1-based):")
for n in checks_h:
    print(f"  auth {n}: PDB={hmap.get(n)} UniProt={hum[n-1]} match={hmap.get(n)==hum[n-1]}")
# whole-construct match
lo,hi=239,348
ok=all(hmap.get(i)==hum[i-1] for i in range(lo,hi+1) if i in hmap)
print(f"  all present residues in human construct window {lo}-{hi} match UniProt: {ok}")
print("7W80 chain B author# vs mouse P97481 and human Q99814:")
for n in checks_m:
    print(f"  auth {n}: PDB={mmap.get(n)} mouse={mus[n-1]} human={hum[n-1]} matchM={mmap.get(n)==mus[n-1]} matchH={mmap.get(n)==hum[n-1]}")
okm=all(mmap.get(i)==mus[i-1] for i in range(lo,hi+1) if i in mmap)
okh=all(mmap.get(i)==hum[i-1] for i in range(lo,hi+1) if i in mmap)
print(f"  window {lo}-{hi}: matches mouse={okm} matches human={okh}")

# ARNT cross-chain contacts at 5A
d=json.load(open("data/contacts_7w80_5tbm_5ufp.json"))
for e in d:
    c=e["copies"][0]
    chains=set(x["chain"] for x in c["contacts_5A"])
    print(e["pid"], "chains within 5.0A of ligand:", chains,
          "| n residues <=4A:", len(c["contacts_4A"]), "| n <=5A:", len(c["contacts_5A"]))

# pairwise contact-set overlap at 4A
sets={e["pid"]:set(x["auth_seq"] for x in e["copies"][0]["contacts_4A"]) for e in d}
ids=list(sets)
print("\n4A contact-set overlap:")
for i in ids:
    row=[]
    for j in ids:
        row.append(f"{len(sets[i]&sets[j])}/{len(sets[i]|sets[j])}")
    print(" ", i, dict(zip(ids,row)))
d2=json.load(open("data/contacts_6e3u_9i64.json"))
for e in d2:
    s=set(x["auth_seq"] for x in e["copies"][0]["contacts_4A"])
    print(e["pid"], e["ligand"], "4A set size", len(s),
          "| overlap with 5TBM human set:", len(s & sets["5tbm"]),
          "| contains G323:", 323 in s)
