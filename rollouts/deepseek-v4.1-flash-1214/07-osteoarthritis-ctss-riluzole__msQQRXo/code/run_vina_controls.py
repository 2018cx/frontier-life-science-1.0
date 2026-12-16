import json
import re
import subprocess
import concurrent.futures
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score


OUT = Path('/app/analysis/out')
VINA = '/app/analysis/pydeps/vina_1.2.7_linux_aarch64'
RECEPTOR = OUT / '4P6G_receptor.pdbqt'
CENTER = (29.5268, -19.7334, 17.1623)
BOX = (22, 22, 22)
OUTDIR = OUT / 'vina_controls'
OUTDIR.mkdir(exist_ok=True)

props = json.load(open(OUT / 'aid501_selected_properties.json'))
active = [(i, x) for i, x in enumerate(props) if x['AID501_group'] == 'active']
inactive = [(i, x) for i, x in enumerate(props) if x['AID501_group'] == 'inactive']

# Exhaustively select disjoint active/inactive pairs with the closest molecular weights.
candidates = []
for ai, a in active:
    for ii, b in inactive:
        dm = abs(float(a['MolecularWeight']) - float(b['MolecularWeight']))
        candidates.append((dm, ai, ii))
candidates.sort()
used_active, used_inactive, pairs = set(), set(), []
for dm, ai, ii in candidates:
    if ai in used_active or ii in used_inactive:
        continue
    used_active.add(ai)
    used_inactive.add(ii)
    pairs.append((ai, ii, dm))
    if len(pairs) == 10:
        break

selected_indices = [0]  # control-1 is riluzole CID 5070
for ai, ii, _ in pairs:
    selected_indices.extend([ai, ii])


def parse_vina_affinity(text):
    rows = []
    in_table = False
    for line in text.splitlines():
        if re.match(r'\s*1\s+[-0-9.]+\s+', line):
            parts = line.split()
            rows.append(float(parts[1]))
    if not rows:
        raise RuntimeError('No Vina modes found')
    return rows


def run_one(index):
    ligand = OUT / 'ligands_pdbqt' / f'control-{index + 1}.pdbqt'
    out_pdbqt = OUTDIR / f'control-{index + 1}.pdbqt'
    log_path = OUTDIR / f'control-{index + 1}.log'
    cid = props[index]['CID']
    cmd = [
        VINA,
        '--receptor', str(RECEPTOR),
        '--ligand', str(ligand),
        '--center_x', str(CENTER[0]),
        '--center_y', str(CENTER[1]),
        '--center_z', str(CENTER[2]),
        '--size_x', str(BOX[0]),
        '--size_y', str(BOX[1]),
        '--size_z', str(BOX[2]),
        '--exhaustiveness', '8',
        '--num_modes', '3',
        '--seed', str(20261216 + cid % 100000),
        '--cpu', '1',
        '--out', str(out_pdbqt),
    ]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, timeout=1200)
    log_path.write_text(res.stdout)
    if res.returncode != 0:
        return {'ok': False, 'index': index, 'CID': cid, 'returncode': res.returncode}
    modes = parse_vina_affinity(res.stdout)
    return {
        'ok': True,
        'index': index,
        'CID': cid,
        'modes': modes,
        'best_affinity_kcal_mol': modes[0],
        'reasonably_exhaustive': True,
    }


def main():
    raw_results = OUTDIR / 'raw_results.json'
    if raw_results.exists():
        cached = json.loads(raw_results.read_text())
        if {x['index'] for x in cached} == set(selected_indices) and all(x['ok'] for x in cached):
            results = cached
            print('Reusing completed Vina results', len(results), flush=True)
        else:
            results = None
    else:
        results = None
    if results is None:
        results = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            futures = [ex.submit(run_one, index) for index in selected_indices]
            for f in concurrent.futures.as_completed(futures):
                r = f.result()
                results.append(r)
                print(r['index'], r['CID'], r.get('best_affinity_kcal_mol'), r.get('ok'), flush=True)
    (OUTDIR / 'raw_results.json').write_text(json.dumps(results, indent=2))
    failures = [r for r in results if not r['ok']]
    if failures:
        raise RuntimeError(f'Vina failures: {failures}')

    by_idx = {r['index']: r for r in results}
    rows = []
    for ai, ii, dm in pairs:
        a, b = props[ai], props[ii]
        rows.append({
            'pair': len(rows) + 1,
            'active_CID': a['CID'], 'inactive_CID': b['CID'],
            'active_MW': float(a['MolecularWeight']),
            'inactive_MW': float(b['MolecularWeight']),
            'abs_MW_difference': dm,
            'active_heavy_atoms': int(a['HeavyAtomCount']),
            'inactive_heavy_atoms': int(b['HeavyAtomCount']),
            'active_vina_top': by_idx[ai]['best_affinity_kcal_mol'],
            'inactive_vina_top': by_idx[ii]['best_affinity_kcal_mol'],
            'delta_active_minus_inactive': (
                by_idx[ai]['best_affinity_kcal_mol'] -
                by_idx[ii]['best_affinity_kcal_mol']
            ),
            'active_LE': -by_idx[ai]['best_affinity_kcal_mol'] / int(a['HeavyAtomCount']),
            'inactive_LE': -by_idx[ii]['best_affinity_kcal_mol'] / int(b['HeavyAtomCount']),
        })
    pairs_df = pd.DataFrame(rows)
    pairs_df.to_csv(OUTDIR / 'matched_pair_results.csv', index=False)
    delta = pairs_df['delta_active_minus_inactive'].to_numpy()
    paired_p = stats.wilcoxon(delta, alternative='less').pvalue
    rprop_best = by_idx[0]['best_affinity_kcal_mol']
    ril = props[0]
    active_scores = pairs_df['active_vina_top'].to_numpy()
    inactive_scores = pairs_df['inactive_vina_top'].to_numpy()
    both_scores = np.r_[active_scores, inactive_scores]
    both_le = np.r_[pairs_df['active_LE'].to_numpy(), pairs_df['inactive_LE'].to_numpy()]
    labels = np.r_[np.ones(len(active_scores)), np.zeros(len(inactive_scores))]
    summary = {
        'receptor': '4P6G chain A human cathepsin S (1.58 A)',
        'redock_positive_control': {
            'ligand': '2FZ', 'source_PDB': '4P6G',
            'top_mode_RMSD_heavy_atom_A': 0.568,
            'top_affinity_kcal_mol': -8.683,
        },
        'matched_pairs': len(pairs),
        'box_A': BOX,
        'center': CENTER,
        'exhaustiveness_per_ligand': 8,
        'vina_seed_base': 20261216,
        'active_mean_top_affinity': float(active_scores.mean()),
        'inactive_mean_top_affinity': float(inactive_scores.mean()),
        'mean_delta_active_minus_inactive': float(delta.mean()),
        'paired_wilcoxon_one_sided_p_active_more_negative': float(paired_p),
        'actives_more_negative_than_pair_n': int((delta < 0).sum()),
        'raw_affinity_roc_auc_active_vs_inactive': float(
            roc_auc_score(labels, -both_scores)
        ),
        'LE_roc_auc_active_vs_inactive': float(
            roc_auc_score(labels, both_le)
        ),
        'riluzole': {
            'CID': 5070,
            'top_affinity_kcal_mol': rprop_best,
            'modes_kcal_mol': by_idx[0]['modes'],
            'heavy_atoms': int(ril['HeavyAtomCount']),
            'LE': -rprop_best / int(ril['HeavyAtomCount']),
            'number_of_controls_more_favorable_than_riluzole':
                int(sum(x < rprop_best for x in both_scores)),
            'control_compounds_total': len(both_scores),
            'percent_actives_more_favorable_than_riluzole':
                float(100 * np.mean(active_scores < rprop_best)),
            'percent_inactives_more_favorable_than_riluzole':
                float(100 * np.mean(inactive_scores < rprop_best)),
            'percent_actives_less_favorable_than_riluzole':
                float(100 * np.mean(active_scores > rprop_best)),
            'percent_inactives_less_favorable_than_riluzole':
                float(100 * np.mean(inactive_scores > rprop_best)),
        },
        'note': ('Docking is a prediction. The direct AID 501 biochemical screen '
                 'is the measured functional evidence for riluzole.'),
    }
    (OUTDIR / 'summary.json').write_text(json.dumps(summary, indent=2))
    print('\nSUMMARY')
    print(json.dumps(summary, indent=2))
    print('\nPAIRS')
    print(pairs_df[['pair','active_CID','inactive_CID','abs_MW_difference',
                    'active_vina_top','inactive_vina_top','delta_active_minus_inactive']]
          .to_string(index=False))


if __name__ == '__main__':
    main()
