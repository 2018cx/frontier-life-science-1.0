import json, sys
from Bio import PDB
from Bio.PDB import SASA, NeighborSearch
from Bio.PDB.Polypeptide import protein_letters_3to1
from Bio import Align

CONTACT_CUT = 4.5
POLAR_CUT = 3.5
SALT_CUT = 4.0
POS = {'LYS': {'NZ'}, 'ARG': {'NH1', 'NH2', 'NE'}}
NEG = {'ASP': {'OD1', 'OD2'}, 'GLU': {'OE1', 'OE2'}}
DOMAINS = {'I (L1)': (52, 172), 'II (CR1)': (189, 343),
           'III (L2)': (366, 484), 'IV (CR2/GF_recep_IV)': (511, 642)}

def domain_of(pos):
    for name, (lo, hi) in DOMAINS.items():
        if lo <= pos <= hi:
            return name
    return 'linker/other'

def parse(path):
    return PDB.PDBParser(QUIET=True).get_structure('s', path)

def std_residues(model, chains):
    out = []
    for cid in chains:
        for res in model[cid].get_residues():
            if res.id[0] == ' ':
                out.append(res)
    return out

def chain_seq(model, cid):
    seq, resseqs = [], []
    for res in model[cid].get_residues():
        if res.id[0] != ' ':
            continue
        aa = protein_letters_3to1.get(res.resname, 'X')
        seq.append(aa)
        resseqs.append(res.id[1])
    return ''.join(seq), resseqs

def residue_sasa(structure, keep_chains):
    m = structure[0]
    for c in list(m):
        if c.id not in keep_chains:
            m.detach_child(c.id)
    SASA.ShrakeRupley(probe_radius=1.40, n_points=200).compute(structure, level='R')
    out = {}
    for res in m.get_residues():
        if res.id[0] == ' ':
            out[(m.id if False else res.get_parent().id, res.id[1])] = float(res.sasa)
    return out

def uniprot_sequence(path):
    seq = []
    grab = False
    with open(path) as fh:
        for line in fh:
            if line.startswith('SQ   '):
                grab = True
                continue
            if grab:
                if line.startswith('//'):
                    break
                seq.append(line[5:].replace(' ', '').strip())
    return ''.join(seq)

def map_to_uniprot(pdb_seq, pdb_resseqs, uni_seq):
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    al = aligner.align(uni_seq, pdb_seq)[0]
    aligned = al.aligned
    mapping = {}
    for (us, ue), (ps, pe) in zip(aligned[0], aligned[1]):
        for k in range(ue - us):
            mapping[pdb_resseqs[ps + k]] = int(us + k + 1)
    return mapping, al.score

def analyze(pdb_path, ag_chain, ab_chains, label, uni_seq):
    structure = parse(pdb_path)
    model = structure[0]
    ab_set = set(ab_chains)
    atoms = [a for a in model.get_atoms() if a.element != 'H'
             and a.get_parent().id[0] == ' '
             and a.get_parent().get_parent().id in (ab_set | {ag_chain})]
    ns = NeighborSearch(atoms)
    pairs = ns.search_all(CONTACT_CUT, level='A')
    contacts, polar, salt = [], [], []
    ag_if, ab_if = {}, {}
    for a1, a2 in pairs:
        c1, c2 = a1.get_parent().get_parent().id, a2.get_parent().get_parent().id
        pair_chains = {c1, c2}
        if c1 == c2 or ag_chain not in pair_chains or not (pair_chains & ab_set):
            continue
        ab_at, ag_at = (a1, a2) if c1 in ab_set else (a2, a1)
        d = float(ab_at - ag_at)
        r_ab, r_ag = ab_at.get_parent(), ag_at.get_parent()
        ab_if.setdefault((r_ab.get_parent().id, r_ab.id[1], r_ab.resname), 1e9)
        ag_if.setdefault((r_ag.id[1], r_ag.resname), 1e9)
        ab_if[(r_ab.get_parent().id, r_ab.id[1], r_ab.resname)] = min(ab_if[(r_ab.get_parent().id, r_ab.id[1], r_ab.resname)], d)
        ag_if[(r_ag.id[1], r_ag.resname)] = min(ag_if[(r_ag.id[1], r_ag.resname)], d)
        contacts.append((r_ab.get_parent().id, r_ab.resname, r_ab.id[1], ab_at.name,
                         r_ag.resname, r_ag.id[1], ag_at.name, round(d, 2)))
        if ab_at.name[0] in 'NO' and ag_at.name[0] in 'NO' and d <= POLAR_CUT:
            polar.append((r_ab.get_parent().id, r_ab.resname, r_ab.id[1], ab_at.name,
                          r_ag.resname, r_ag.id[1], ag_at.name, round(d, 2)))
        if (r_ab.resname in POS and ab_at.name in POS[r_ab.resname]
                and r_ag.resname in NEG and ag_at.name in NEG[r_ag.resname]) or \
           (r_ag.resname in POS and ag_at.name in POS[r_ag.resname]
                and r_ab.resname in NEG and ab_at.name in NEG[r_ab.resname]):
            if d <= SALT_CUT:
                salt.append((r_ab.get_parent().id, r_ab.resname, r_ab.id[1], ab_at.name,
                             r_ag.resname, r_ag.id[1], ag_at.name, round(d, 2)))
    # SASA / buried surface area
    sasa_complex = residue_sasa(parse(pdb_path), ab_set | {ag_chain})
    sasa_ab = residue_sasa(parse(pdb_path), ab_set)
    sasa_ag = residue_sasa(parse(pdb_path), ag_chain and {ag_chain})
    bsa_rows = []
    for key, sep in (list(sasa_ab.items()) + list(sasa_ag.items())):
        comp = sasa_complex.get(key, 0.0)
        delta = sep - comp
        if delta > 1.0:
            bsa_rows.append((key[0], key[1], round(sep, 1), round(comp, 1), round(delta, 1)))
    total_delta = sum(r[4] for r in bsa_rows)
    # antigen sequence -> UniProt mapping
    ag_seq, ag_resseqs = chain_seq(model, ag_chain)
    mapping, score = map_to_uniprot(ag_seq, ag_resseqs, uni_seq)
    epitope = []
    for (resseq, resname), mind in sorted(ag_if.items()):
        up = mapping.get(resseq)
        epitope.append({'pdb_resseq': resseq, 'res': resname,
                        'uniprot_pos': up, 'domain': domain_of(up) if up else 'n/a',
                        'min_dist_A': round(mind, 2)})
    paratope = [{'chain': c, 'resseq': r, 'res': rn, 'min_dist_A': round(d, 2)}
                for (c, r, rn), d in sorted(ab_if.items(), key=lambda kv: (kv[0][0], kv[0][1]))]
    # hetero (e.g. glycans) near the antibody
    het_near = set()
    all_atoms = list(model.get_atoms())
    ns2 = NeighborSearch(all_atoms)
    for a in all_atoms:
        if a.get_parent().get_parent().id == ag_chain and a.get_parent().id[0] != ' ':
            for nb in ns2.search(a.get_coord(), 5.0, level='R'):
                if nb.get_parent().id in ab_set:
                    het_near.add((a.get_parent().resname, a.get_parent().id[1]))
    result = {
        'label': label, 'pdb': pdb_path.split('/')[-1],
        'n_contact_pairs_4.5A': len(contacts),
        'n_polar_contacts_3.5A': len(polar), 'polar_contacts': polar,
        'n_salt_bridges_4.0A': len(salt), 'salt_bridges': salt,
        'antigen_interface_residues': len(ag_if),
        'antibody_interface_residues': len(ab_if),
        'total_SASA_loss_A2': round(total_delta, 1),
        'BSA_per_side_A2': round(total_delta / 2, 1),
        'bsa_residues': bsa_rows,
        'epitope': epitope, 'paratope': paratope,
        'hetero_antigen_residues_within_5A_of_ab': sorted(map(str, het_near)),
        'align_score': score, 'antigen_residues_modeled': len(ag_seq),
    }
    return result

if __name__ == '__main__':
    uni = uniprot_sequence('/app/analysis/data/P04626.txt')
    jobs = [
        ('/app/analysis/data/1N8Z.pdb', 'C', ['A', 'B'], 'trastuzumab-HER2 (1N8Z, X-ray 2.52A)'),
        ('/app/analysis/data/1S78.pdb', 'A', ['C', 'D'], 'pertuzumab-HER2 (1S78, X-ray 3.25A)'),
    ]
    allres = []
    for path, ag, abch, label in jobs:
        r = analyze(path, ag, abch, label, uni)
        allres.append(r)
        with open(f"/app/analysis/results/{r['pdb'].replace('.pdb','')}_interface.json", 'w') as fh:
            json.dump(r, fh, indent=1, default=lambda o: float(o) if hasattr(o, 'item') else str(o))
        print('=' * 70)
        print(label)
        print(f"contact atom pairs (<=4.5A): {r['n_contact_pairs_4.5A']}")
        print(f"polar contacts (<=3.5A): {r['n_polar_contacts_3.5A']}; salt bridges (<=4.0A): {r['n_salt_bridges_4.0A']}")
        print(f"interface residues: antigen={r['antigen_interface_residues']} antibody={r['antibody_interface_residues']}")
        print(f"total SASA loss={r['total_SASA_loss_A2']} A2; BSA per side={r['BSA_per_side_A2']} A2")
        print('epitope (UniProt mapped):')
        for e in r['epitope']:
            print('  ', e)
        print('salt bridges:', r['salt_bridges'])
        print('hetero near interface:', r['hetero_antigen_residues_within_5A_of_ab'])
    with open('/app/analysis/results/interfaces_summary.json', 'w') as fh:
        json.dump(allres, fh, indent=1, default=lambda o: float(o) if hasattr(o, 'item') else str(o))
