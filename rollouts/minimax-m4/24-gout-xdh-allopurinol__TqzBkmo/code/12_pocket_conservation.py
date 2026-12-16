"""Sequence-align bovine XOR (8J79) and human XDH (2E1Q) and map the ligand-pocket residues."""
import sys
sys.path.insert(0, '/app/analysis')
from pdbtools import parse_pdb
import numpy as np

AA3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H',
       'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W',
       'TYR':'Y','VAL':'V','MSE':'M','SEC':'U','PYL':'O'}

def seq_and_index(pid, chain=None):
    at = parse_pdb(f'/app/data/raw/pdb/{pid}.pdb')
    chains = {}
    for a in at:
        if a['rec'] == 'ATOM' and a['name'] == 'CA':
            chains.setdefault(a['chain'], []).append(a)
    ch = chain or max(chains, key=lambda c: len(chains[c]))
    seen = {}
    for a in chains[ch]:
        seen.setdefault(a['resi'], a['resn'])
    items = sorted(seen.items())
    seq = ''.join(AA3.get(r, 'X') for _, r in items)
    return seq, items, ch

bov_seq, bov_items, bov_ch = seq_and_index('8J79')
hum_seq, hum_items, hum_ch = seq_and_index('2E1Q')
print(f'bovine 8J79 chain {bov_ch}: {len(bov_seq)} residues; human 2E1Q chain {hum_ch}: {len(hum_seq)} residues', flush=True)

# Needleman-Wunsch
def nw(s1, s2, match=2, mismatch=-1, gap=-2):
    n, m = len(s1), len(s2)
    S = np.zeros((n+1, m+1), dtype=np.int32)
    S[:, 0] = gap*np.arange(n+1); S[0, :] = gap*np.arange(m+1)
    for i in range(1, n+1):
        for j in range(1, m+1):
            S[i, j] = max(S[i-1, j-1] + (match if s1[i-1] == s2[j-1] else mismatch), S[i-1, j] + gap, S[i, j-1] + gap)
    i, j = n, m; a1 = []; a2 = []
    while i > 0 and j > 0:
        if S[i, j] == S[i-1, j-1] + (match if s1[i-1] == s2[j-1] else mismatch):
            a1.append(s1[i-1]); a2.append(s2[j-1]); i -= 1; j -= 1
        elif S[i, j] == S[i-1, j] + gap:
            a1.append(s1[i-1]); a2.append('-'); i -= 1
        else:
            a1.append('-'); a2.append(s2[j-1]); j -= 1
    while i > 0: a1.append(s1[i-1]); a2.append('-'); i -= 1
    while j > 0: a1.append('-'); a2.append(s2[j-1]); j -= 1
    return ''.join(reversed(a1)), ''.join(reversed(a2))

a1, a2 = nw(bov_seq, hum_seq)
ident = sum(x == y for x, y in zip(a1, a2)) / len(a1)
print(f'global alignment: {len(a1)} columns, identity = {ident*100:.1f}%', flush=True)

# map bovine residue numbers -> human
bov2hum = {}
i = j = 0
for x, y in zip(a1, a2):
    if x != '-':
        bi = bov_items[i][0]; i += 1
    if y != '-':
        hj = hum_items[j][0]; j += 1
    if x != '-' and y != '-':
        bov2hum[bi] = (hj, y)

pocket = [802, 880, 914, 1008, 1009, 1010, 1078, 1079]
print('\n=== pocket residues (4 A from oxipurinol in 8J79) mapped onto human XDH (2E1Q) ===', flush=True)
res_name = {i: r for i, r in bov_items}
for p in pocket:
    h = bov2hum.get(p)
    print(f'  bovine {res_name[p]}{p} -> human {h[1]}{h[0]}' if h else f'  bovine {res_name[p]}{p} -> not aligned')
