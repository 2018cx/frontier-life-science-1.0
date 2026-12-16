"""Kinase-domain identity between AAK1 and the JAKs / GAK (UniProt domain coordinates fetched from the UniProt API)."""
import json, requests, pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from io import StringIO
doms = json.load(open('/app/data/raw/uniprot_kinase_domains.json'))
seqs = {}
for acc, (name, desc, s, e) in doms.items():
    fa = requests.get(f'https://rest.uniprot.org/uniprotkb/{acc}.fasta', timeout=40).text
    full = str(next(SeqIO.parse(StringIO(fa), 'fasta')).seq); seqs[acc] = full[s - 1:e]
al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -11; al.extend_gap_score = -1
rows = []
names = {k: v[0] for k, v in doms.items()}
for a in doms:
    for b in doms:
        if a >= b: continue
        best = al.align(seqs[a], seqs[b])[0]
        n = min(len(seqs[a]), len(seqs[b])); ident = best.counts().identities
        rows.append((names[a], names[b], len(seqs[a]), len(seqs[b]), ident, round(100 * ident / n, 1)))
df = pd.DataFrame(rows, columns=['kinase_A', 'kinase_B', 'len_A', 'len_B', 'identical', 'percent_identity_over_shorter'])
df.to_csv('/app/analysis/tables/kinase_domain_identity.csv', index=False); print(df.to_string())
print({k: (len(v)) for k, v in seqs.items()})
open('/app/data/raw/kinase_domains.fasta', 'w').write(''.join(f'>{k}\n{v}\n' for k, v in seqs.items()))
