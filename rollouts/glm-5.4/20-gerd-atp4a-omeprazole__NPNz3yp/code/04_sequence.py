#!/usr/bin/env python3
"""Sequence-level analysis of ATP4A / ATP4B.

 1. Pairwise identity of human ATP4A with the other human P-type ATPases that could,
    in principle, pump H+ (SERCA1-3, the non-gastric H+/K+-ATPase ATP12A, Na/K-ATPase alpha 1).
 2. Position of the catalytic P-type ATPase motifs (phosphorylation site DKTGT, actuator TGES,
    P-domain KGAPE / DPPR) in ATP4A and in the comparators.
 3. Conservation across mammals + chicken of every cysteine of ATP4A (the acid-activated
    PPIs are understood to act through cysteine residues; we only report conservation).
 4. N-X-S/T sequons in the beta subunit ATP4B.
"""
import glob, os, re
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

RAW = "/app/data/raw"
OUT = "/app/analysis/out"
os.makedirs(OUT, exist_ok=True)
log = open(os.path.join(OUT, "sequence_log.txt"), "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); log.write(s + "\n")


def load(gene, tax="9606"):
    p = os.path.join(RAW, f"uniprot_{gene}.fasta" if tax == "9606" else f"uniprot_ATP4A_tax{tax}.fasta")
    if not os.path.exists(p):
        return None
    recs = list(SeqIO.parse(p, "fasta"))
    return recs[0] if recs else None


al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -11
al.extend_gap_score = -1
al.mode = "global"


def identity(a, b):
    if a is None or b is None:
        return None
    m = al.align(a.seq, b.seq)[0]
    aln = str(m)
    ident = sum(1 for x, y in zip(*aln.split("\n")) if x == y and x != "-")
    cols = len(aln.split("\n")[0])
    return ident, cols, len(a), len(b)


human = {g: load(g) for g in ["ATP4A", "ATP4B", "ATP12A", "ATP2A1", "ATP2A2", "ATP2A3", "ATP1A1", "ATP1A2", "ATP1A3", "ATP1A4"]}
say("== loaded human sequences ==")
for g, r in human.items():
    say(f"{g:6s} {r.id if r else 'MISSING':14s} length={len(r.seq) if r else '-'}")

a4a = human["ATP4A"]
say("\n== global alignment of human ATP4A to other human P-type ATPases (BLOSUM62, gap open -11 / extend -1) ==")
say(f"{'partner':8s} {'identical':>9s} {'aln_cols':>8s} {'%id':>6s} {'partner_len':>11s}")
for g in ["ATP2A1", "ATP2A2", "ATP2A3", "ATP12A", "ATP1A1", "ATP1A2", "ATP1A3", "ATP1A4"]:
    r = identity(a4a, human[g])
    if r:
        say(f"{g:8s} {r[0]:9d} {r[1]:8d} {100 * r[0] / r[1]:6.1f} {r[3]:11d}")

say("\n== P-type ATPase catalytic motifs (1-based positions in the human sequence) ==")
motifs = {"phosphorylation DKTGT": r"DKTGT", "actuator TGES": r"TGES", "P-domain KGAPE": r"KGAPE",
          "P-domain DPPR": r"DPPR", "P-domain MGDG": r"MGDG", "ISLT": r"ISLT", "TGDGVNDP": r"TGDGVNDP"}
rows = []
for g in ["ATP4A", "ATP2A1", "ATP2A2", "ATP2A3", "ATP12A", "ATP1A1"]:
    r = human[g]
    hits = {k: [m.start() + 1 for m in re.finditer(v, str(r.seq))] for k, v in motifs.items()}
    rows.append((g, hits))
    say(f"{g:6s} " + "  ".join(f"{k}={v}" for k, v in hits.items()))
say(f"ATP4B   DKTGT={[m.start() + 1 for m in re.finditer('DKTGT', str(human['ATP4B'].seq))]} "
    f"(beta subunit is not expected to carry the catalytic motif)")

say("\n== cysteines ==")
for g in ["ATP4A", "ATP4B", "ATP2A1", "ATP2A2", "ATP2A3", "ATP12A", "ATP1A1"]:
    s = str(human[g].seq)
    say(f"{g:6s} length={len(s):5d} Cys={s.count('C'):3d} ({100 * s.count('C') / len(s):.2f}%) "
        f"positions={[i + 1 for i, c in enumerate(s) if c == 'C']}")

say("\n== conservation of ATP4A cysteines in orthologs (residue aligned to each human Cys) ==")
hs = str(a4a.seq)
cys_pos = [i for i, c in enumerate(hs) if c == "C"]
cons = {i: 0 for i in cys_pos}
for tax in [9598, 9823, 9615, 10116, 10090, 9031]:  # chimp, pig, rabbit, rat, mouse, chicken
    o = load("ATP4A", tax=tax)
    if o is None:
        say(tax, "MISSING"); continue
    m = al.align(hs, str(o.seq))[0]
    # build coordinate map human index -> ortholog index
    mapped = dict(zip(m.indices[0], m.indices[1]))
    ident = sum(1 for i in mapped if hs[i] == str(o.seq)[mapped[i]])
    cons_c = sum(1 for i in cys_pos if i in mapped and str(o.seq)[mapped[i]] == "C")
    say(f"{o.id:14s} len={len(o.seq):5d} identity_to_human={100 * ident / len(hs):5.1f}%  "
        f"cysteines={str(o.seq).count('C'):3d}  human Cys conserved={cons_c}/{len(cys_pos)}")
    for i in cys_pos:
        if i in mapped and str(o.seq)[mapped[i]] == "C":
            cons[i] += 1
say("\nhuman ATP4A Cys (1-based) : number of orthologs (of those loaded) with Cys at the aligned position")
for i in cys_pos:
    say(f"  C{i + 1:4d}: {cons[i]}")

say("\n== ATP4B N-glycosylation sequons (N[^P][ST]) ==")
b = str(human["ATP4B"].seq)
say("sequons at N positions:", [m.start() + 1 for m in re.finditer(r"(?=N[^P][ST])", b)])
log.close()
