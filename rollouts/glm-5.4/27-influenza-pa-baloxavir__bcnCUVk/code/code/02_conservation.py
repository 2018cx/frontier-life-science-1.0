"""Step 2: link 1 - conservation of the N-terminal PA endonuclease region across influenza A and B.

Input : /app/data/raw/PA_A_rev.fasta, PA_B_rev.fasta
Output: /app/analysis/tables/pa_domain_conservation.csv
Numbering follows influenza A reference P03433; the N-terminal 200 residues are compared.
"""
import glob, statistics
from Bio import SeqIO, Align


def load(pattern):
    recs = []
    for f in glob.glob(pattern):
        recs += list(SeqIO.parse(f, "fasta"))
    return recs


def identity(a, b):
    aligner = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1,
                                    substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))
    sA, sB = aligner.align(a, b)[0][0], aligner.align(a, b)[0][1]
    pairs = [(x, y) for x, y in zip(sA, sB) if x != "-" or y != "-"]
    return sum(x == y for x, y in pairs) / max(1, len(pairs))


if __name__ == "__main__":
    A, B = load("/app/data/raw/PA_A_rev.fasta"), load("/app/data/raw/PA_B_rev.fasta")
    ref = next(r for r in A if r.id.startswith("P03433"))
    NTERM = 200
    with open("/app/analysis/tables/pa_domain_conservation.csv", "w") as fh:
        fh.write("accession,virus,pa_length,identity_to_P03433_nterm200,H41,E80,D108,E119,K134\n")
        for tag, recs in (("A", A), ("B", B)):
            for r in recs:
                s = str(r.seq)
                cat = [s[k - 1] if k <= len(s) else "?" for k in (41, 80, 108, 119, 134)]
                fh.write(f"{r.id},{tag},{len(s)},{identity(ref.seq[:NTERM], r.seq[:NTERM]):.3f},{','.join(cat)}\n")
    print("n A =", len(A), "| n B =", len(B))
