import json, sys
sys.path.insert(0, '/app/analysis/scripts')
from struct_analysis import analyze, uniprot_sequence, chain_seq, parse

uni = uniprot_sequence('/app/analysis/data/P04626.txt')
jobs = [
    ('/app/analysis/data/1N8Z.pdb', 'C', ['A', 'B'], '1N8Z trastuzumab Xray2.52'),
    ('/app/analysis/data/6BGT.pdb', 'C', ['A', 'B'], '6BGT trastuzumab-mut Xray2.70'),
    ('/app/analysis/data/6OGE.pdb', 'A', ['D', 'E'], '6OGE trastuzumab cryoEM4.36'),
    ('/app/analysis/data/1S78.pdb', 'A', ['C', 'D'], '1S78 pertuzumab Xray3.25'),
]
results = []
for path, ag, ab, label in jobs:
    r = analyze(path, ag, ab, label, uni)
    results.append(r)
    epitope_pos = [e['uniprot_pos'] for e in r['epitope'] if e['uniprot_pos']]
    print(f"{label}: pairs={r['n_contact_pairs_4.5A']} epitope_res={r['antigen_interface_residues']} "
          f"paratope_res={r['antibody_interface_residues']} polar={r['n_polar_contacts_3.5A']} "
          f"salt={r['n_salt_bridges_4.0A']} BSA/side={r['BSA_per_side_A2']}")
    print('  epitope UniProt:', epitope_pos)
    print('  domains:', sorted({e['domain'] for e in r['epitope']}))

def epitope_set(r):
    return {e['uniprot_pos'] for e in r['epitope'] if e['uniprot_pos']}

t1, t2, t3, p1 = [epitope_set(r) for r in results]
print('\n--- epitope overlap (UniProt positions) ---')
print('1N8Z ∩ 6BGT (trastuzumab, two X-rays):', sorted(t1 & t2), f"n={len(t1 & t2)}")
print('1N8Z ∩ 6OGE (X-ray vs cryo-EM):', sorted(t1 & t3), f"n={len(t1 & t3)}")
print('1N8Z ∩ 1S78 (trastuzumab vs pertuzumab):', sorted(t1 & p1), f"n={len(t1 & p1)}")
print('Jaccard 1N8Z/6BGT:', round(len(t1 & t2) / len(t1 | t2), 3))
print('Jaccard 1N8Z/6OGE:', round(len(t1 & t3) / len(t1 | t3), 3))

print('\n--- Fab sequence identity across independent trastuzumab structures ---')
fab_chains = {'1N8Z': ('/app/analysis/data/1N8Z.pdb', {'LC': 'A', 'HC': 'B'}),
              '6BGT': ('/app/analysis/data/6BGT.pdb', {'LC': 'A', 'HC': 'B'}),
              '6OGE': ('/app/analysis/data/6OGE.pdb', {'LC': 'D', 'HC': 'E'})}
seqs = {}
for name, (path, ch) in fab_chains.items():
    m = parse(path)[0]
    seqs[name] = {k: chain_seq(m, v)[0] for k, v in ch.items()}

def ident(s1, s2):
    n = min(len(s1), len(s2))
    same = sum(a == b for a, b in zip(s1[:n], s2[:n]))
    return same, n, round(100 * same / n, 1)

for chain_type in ('LC', 'HC'):
    a, b = seqs['1N8Z'][chain_type], seqs['6BGT'][chain_type]
    same, n, pct = ident(a, b)
    print(f"{chain_type} 1N8Z vs 6BGT: {same}/{n} = {pct}% identity (len {len(a)} vs {len(b)})")
    a2, b2 = seqs['1N8Z'][chain_type], seqs['6OGE'][chain_type]
    same, n, pct = ident(a2, b2)
    print(f"{chain_type} 1N8Z vs 6OGE: {same}/{n} = {pct}% identity (len {len(a2)} vs {len(b2)})")
with open('/app/analysis/results/struct_convergence.json', 'w') as fh:
    json.dump([{k: v for k, v in r.items() if k not in ('bsa_residues',)} for r in results], fh, indent=1, default=str)
