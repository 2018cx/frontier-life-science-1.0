"""Structural analysis of every PDB entry that contains the osimertinib (CCD YY3) ligand.
Pure-python PDB parsing; contacts and geometry computed here (no external annotations)."""
import os, json, math, itertools
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

PDB_DIR = 'data/pdb'
KEY_POS = [719, 726, 743, 762, 766, 790, 793, 794, 796, 797, 800, 845, 855, 858, 861, 865]

def parse_pdb(path, chains=None):
    atoms, links, meta = [], [], {}
    with open(path) as fh:
        for line in fh:
            rec = line[:6].strip()
            if rec in ('ATOM', 'HETATM'):
                name = line[12:16].strip()
                altloc = line[16]
                resn = line[17:20].strip()
                chain = line[21]
                resi = int(line[22:26])
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                occ = float(line[54:60]) if line[54:60].strip() else 1.0
                bfac = float(line[60:66]) if line[60:66].strip() else 0.0
                elem = line[76:78].strip() or name[0]
                atoms.append(dict(rec=rec, name=name, alt=altloc, resn=resn, chain=chain,
                                  resi=resi, xyz=np.array([x, y, z]), occ=occ, b=bfac, elem=elem))
            elif rec == 'LINK':
                links.append(line.strip())
            elif rec == 'REMARK' and line[7:10].strip() == '2' and 'RESOLUTION' in line:
                meta['resolution'] = line.strip()
            elif rec == 'TITLE':
                meta.setdefault('title', []).append(line[10:].strip())
    return atoms, links, meta

def heavy(a):
    return a['elem'].upper() not in ('H', 'D')

def analyze(pdb_id):
    atoms, links, meta = parse_pdb(f'{PDB_DIR}/{pdb_id}.pdb')
    lig = [a for a in atoms if a['resn'] == 'YY3' and heavy(a)]
    prot = [a for a in atoms if a['rec'] == 'ATOM' and heavy(a)]
    # ligand instance(s): group by chain+resi
    inst = {}
    for a in lig:
        inst.setdefault((a['chain'], a['resi']), []).append(a)
    out = dict(pdb=pdb_id, title=' '.join(meta.get('title', [])), resolution=meta.get('resolution', ''),
               n_lig_instances=len(inst), instances=[])
    # residue identities at key positions (from coordinates, first model)
    res_ident = {}
    for a in prot:
        if a['resi'] in KEY_POS:
            res_ident.setdefault(a['resi'], set()).add((a['resn'], a['chain']))
    out['key_residues'] = {str(k): sorted(v) for k, v in sorted(res_ident.items())}
    for (ch, resi), la in sorted(inst.items()):
        L = np.array([a['xyz'] for a in la])
        rec = dict(chain=ch, resi=resi, n_atoms=len(la))
        # per-residue heavy-atom contacts (min distance < 4.0 A)
        contacts, per_res, hb = {}, {}, []
        for a in prot:
            d = np.linalg.norm(L - a['xyz'], axis=1).min()
            if d < 4.0:
                key = (a['chain'], a['resi'], a['resn'])
                per_res[key] = round(float(d), 2)
        rec['n_contact_residues'] = len(per_res)
        rec['contacts'] = {f'{k[2]}{k[1]}({k[0]})': v for k, v in sorted(per_res.items(), key=lambda kv: kv[1])}
        # key-residue minimum distances
        rec['dist_key'] = {}
        for pos in KEY_POS:
            cand = [a for a in prot if a['resi'] == pos]
            if cand and len(la):
                dmin = min(float(np.linalg.norm(L - a['xyz'], axis=1).min()) for a in cand)
                rec['dist_key'][str(pos)] = round(dmin, 2)
        # H-bond-like contacts: ligand N/O within 3.5 A of protein N/O
        ligNO = [a for a in la if a['elem'].upper() in ('N', 'O')]
        for a in prot:
            if a['elem'].upper() in ('N', 'O'):
                for b in ligNO:
                    d = float(np.linalg.norm(a['xyz'] - b['xyz']))
                    if d <= 3.5:
                        hb.append((f"{a['resn']}{a['resi']}.{a['name']}", b['name'], round(d, 2)))
        rec['hbonds'] = hb
        # covalent check: LINK records mentioning YY3
        rec['link_records'] = [l for l in links if 'YY3' in l]
        # distance from ligand acrylamide beta-carbon to Cys797 SG
        sg = [a for a in prot if a['resi'] == 797 and a['name'] == 'SG']
        if sg:
            rec['dist_C797SG_to_all_lig_atoms'] = {a['name']: round(float(np.linalg.norm(a['xyz'] - sg[0]['xyz'])), 2) for a in la}
        out['instances'].append(rec)
    return out

if __name__ == '__main__':
    ids = json.load(open('data/osimertinib_pdb_ids.json'))
    res = {}
    for i in ids:
        try:
            res[i] = analyze(i)
        except Exception as e:
            print('FAIL', i, e)
    json.dump(res, open('out/struct_analysis.json', 'w'), indent=1)
    for i, r in res.items():
        print('='*100)
        print(i, '|', r['title'][:80], '|', r['resolution'])
        print('  key residues:', {k: v[0][0] for k, v in r['key_residues'].items() if k in ('790', '797', '858')})
        for inst in r['instances'][:2]:
            print(f"  lig chain {inst['chain']} resi {inst['resi']}: contact residues={inst['n_contact_residues']}")
            print('   dist_key:', inst['dist_key'])
            print('   LINK:', inst['link_records'])
            d797 = inst.get('dist_C797SG_to_all_lig_atoms', {})
            near = sorted(d797.items(), key=lambda kv: kv[1])[:3]
            print('   closest ligand atoms to C797 SG:', near)
            print('   H-bond-like:', inst['hbonds'][:8])
