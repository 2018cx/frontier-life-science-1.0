"""Step 2: run every docking job (AutoDock Vina 1.2.5, vina scoring, rigid receptor, box centred on the co-crystal
ligand of each structure). One process per job, 6 in parallel; scores parsed into a table."""
import json, subprocess, pandas as pd, os, sys, time
from concurrent.futures import ThreadPoolExecutor
D = '/app/data/raw/dock'
recs = json.load(open(f'{D}/rec/boxes.json')); jobs = pd.read_csv(sys.argv[2] if len(sys.argv) > 2 else f'{D}/jobs.csv')
EXH = int(sys.argv[1]) if len(sys.argv) > 1 else 2; BOX = 18; PAR = 3
def run(j):
    rec = recs[j.rec]; c = rec['center']; out = f'{D}/out/{j.job}.pdbqt'; log = f'{D}/out/{j.job}.log'
    if not os.path.exists(out):
        cmd = ['/app/analysis/bin/vina', '--receptor', f'{D}/rec/{j.rec}.pdbqt', '--ligand', f'{D}/lig/{j.lig}.pdbqt',
               '--center_x', f'{c[0]:.3f}', '--center_y', f'{c[1]:.3f}', '--center_z', f'{c[2]:.3f}',
               '--size_x', str(BOX), '--size_y', str(BOX), '--size_z', str(BOX), '--exhaustiveness', str(EXH), '--cpu', '1', '--seed', '42',
               '--num_modes', '9', '--out', out]
        with open(log, 'w') as f: subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    return j.job
os.makedirs(f'{D}/out', exist_ok=True)
t0 = time.time()
with ThreadPoolExecutor(PAR) as ex:
    for i, _ in enumerate(ex.map(run, [r for _, r in jobs.iterrows()])): print(i + 1, len(jobs), round(time.time() - t0), flush=True)
rows = []
for _, j in jobs.iterrows():
    try: lines = [l for l in open(f'{D}/out/{j.job}.pdbqt') if l.startswith('REMARK VINA RESULT')]
    except FileNotFoundError: continue
    scores = [float(l.split()[3]) for l in lines]
    if scores: rows.append(dict(job=j.job, receptor=j.rec, ligand=j.lig, best=scores[0], second=scores[1] if len(scores) > 1 else None))
pd.DataFrame(rows).to_csv('/app/analysis/tables/docking_scores.csv', index=False)
