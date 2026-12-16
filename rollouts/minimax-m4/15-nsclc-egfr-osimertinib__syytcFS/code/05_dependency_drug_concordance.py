"""Does the cellular effect of osimertinib track the genetic dependency on its target?
Genome-wide Spearman correlation between each gene's CRISPR dependency (Chronos) and
the drug's AUC across cell lines, for osimertinib and for control drugs."""
import pandas as pd, numpy as np, json
from scipy import stats

tbl = pd.read_csv('out/genotype_table.csv')
cr = pd.read_pickle('out/depmap_crispr_chronos.pkl')
d = pd.read_csv('data/GDSC2_fitted_dose_response_27Oct23.csv', low_memory=False)
s2m = tbl.dropna(subset=['SangerModelID']).set_index('SangerModelID').ModelID.to_dict()
d['ModelID'] = d.SANGER_MODEL_ID.map(s2m)
genes = [c.split(' ')[0] for c in cr.columns]
X = cr.to_numpy()
line2row = {m: i for i, m in enumerate(cr.index)}

def rank(v):
    return stats.rankdata(v)

def scan(drug):
    sub = d[(d.DRUG_NAME == drug)].dropna(subset=['ModelID', 'AUC'])
    sub = sub[sub.ModelID.isin(cr.index)]
    rows = [line2row[m] for m in sub.ModelID]
    auc = sub.AUC.values
    r_auc = rank(auc)
    out = []
    for j, g in enumerate(genes):
        v = X[rows, j]
        ok = np.isfinite(v)
        if ok.sum() < 100: continue
        rv = rank(v[ok])
        ra = rank(auc[ok])
        c = np.corrcoef(rv, ra)[0, 1]
        out.append((g, c, int(ok.sum())))
    df = pd.DataFrame(out, columns=['gene', 'spearman', 'n']).sort_values('spearman', ascending=False)
    return df

for drug in ['Osimertinib', 'Erlotinib', 'Gefitinib', 'Afatinib', 'Camptothecin', 'Cisplatin', 'Paclitaxel', 'Trametinib', 'Bortezomib']:
    df = scan(drug)
    r = df.reset_index(drop=True)
    eg = r[r.gene == 'EGFR']
    pos = int(eg.index[0]) + 1
    print(f'{drug:14s} n_lines={int(r.n.iloc[0]):4d}  EGFR spearman={eg.spearman.iloc[0]:+.3f}  rank={pos:5d}/{len(r)} '
          f'(top {100*pos/len(r):.2f}%)   top5={list(r.head(5).gene)}')
    if drug == 'Osimertinib':
        r.to_csv('out/osimertinib_dependency_concordance.csv', index=False)
        print('   top 20 genes most concordant with osimertinib sensitivity (positive = dependent lines are more sensitive):')
        print(r.head(20).to_string(index=False))
