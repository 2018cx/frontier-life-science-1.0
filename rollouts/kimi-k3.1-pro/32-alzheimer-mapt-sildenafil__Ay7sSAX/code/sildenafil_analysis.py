from pathlib import Path
import json
import re

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

ROOT = Path('/app')
d = pd.read_csv(ROOT/'data/raw/PXD059519_report.unique_genes_matrix.tsv', sep='\t')
rows = []
for col in d.columns[1:]:
    name = col.removesuffix('.d.dia').rsplit('\\', 1)[-1]
    parts = name.split('_')
    line = parts[0]
    treatment = 'Sildenafil' if parts[1].lower() == 'd' else 'DMSO'
    assert parts[1] in ['d', 'UT'] and parts[-2] == '1'
    disease = 'Control' if line in ['NCRM1', 'smA3', 'smB12', 'smC11'] else 'ATP6'
    rows.append({'column': col, 'line': line, 'disease': disease,
                 'treatment': treatment, 'replicate': int(parts[2]),
                 'acquisition_rep': int(parts[-1].removesuffix('.d'))})
meta = pd.DataFrame(rows).sort_values(['line', 'replicate', 'treatment']).reset_index(drop=True)
meta.to_csv(ROOT/'analysis/tables/PXD059519_sample_annotation.tsv', sep='\t', index=False)
assert len(meta) == 48
assert len(meta.line.unique()) == 8
assert meta.groupby(['line','treatment']).size().eq(3).all()
assert meta.groupby(['line','replicate']).treatment.nunique().eq(2).all()
print('Sample sizes\n', meta.groupby(['disease','treatment']).size())
print('Cell-line units', sorted(meta.line.unique()))
print('Archive treatment design: 10 micromolar sildenafil or DMSO, 16h; DIA proteomics, n=3 per cell line/condition.')

expr = d.set_index('Genes')
paired = []
for gene, values in expr.iterrows():
    for (line, replicate), sub in meta.groupby(['line','replicate']):
        assert len(sub) == 2
        treated = sub[sub.treatment.eq('Sildenafil')].column.iloc[0]
        control = sub[sub.treatment.eq('DMSO')].column.iloc[0]
        a, b = values[treated], values[control]
        if pd.notna(a) and pd.notna(b):
            paired.append({'gene': gene, 'line': line, 'replicate': replicate,
                           'treated': a, 'control': b,
                           'log2_delta': np.log2(a/b),
                           'raw_delta': a-b})
paired = pd.DataFrame(paired)

# Inference is across cell lines; technical replicate differences describe repeatability within lines.
output = []
for gene, x in paired.groupby('gene'):
    per_line = x.groupby('line').log2_delta.mean()
    if len(per_line) != 8:
        continue
    n_pairs = len(x)
    result = stats.ttest_1samp(per_line, 0)
    interval = result.confidence_interval(.95) if len(per_line) >= 2 else None
    values = per_line.to_numpy()
    n_signs = 2**len(values)
    sign_patterns = 1-2*((np.arange(n_signs)[:, None] >> np.arange(len(values))) & 1)
    null_means = (sign_patterns*values).mean(axis=1)
    p_sign = np.mean(np.abs(null_means) >= abs(values.mean())-1e-12)
    raw_line = x.groupby('line').raw_delta.mean()
    output.append({'gene': gene, 'n_lines': len(per_line),
                   'n_matched_pairs': n_pairs,
                   'mean_log2_delta': per_line.mean(),
                   'median_log2_delta': per_line.median(),
                   'mean_raw_delta': raw_line.mean(),
                   'delta_sd_between_lines': per_line.std(),
                   'CI95_low': interval.low, 'CI95_high': interval.high,
                   'p_line_ttest': result.pvalue,
                   'p_line_exact_sign_permutation': p_sign,
                   'n_lines_positive': int((per_line>0).sum()),
                   'n_pairs_positive': int((x.log2_delta>0).sum())})
out = pd.DataFrame(output).set_index('gene')
out['q_BH_line_ttest'] = multipletests(out.p_line_ttest.fillna(1), method='fdr_bh')[1]
out['q_BH_exact_sign'] = multipletests(out.p_line_exact_sign_permutation, method='fdr_bh')[1]
out.to_csv(ROOT/'analysis/tables/PXD059519_matched_response.tsv', sep='\t')
print('Proteome-tested features', len(out), 'q<0.05', int((out.q_BH_line_ttest < .05).sum()),
      'minimum q', out.q_BH_line_ttest.min())
print('MAPT matched-cell-line analysis\n', out.loc['MAPT'].to_string())

# Directly list paired MAPT intensities rather than relying on a multi-column display.
mapt_pairs = paired[paired.gene.eq('MAPT')]
mapt_pairs.to_csv(ROOT/'analysis/tables/PXD059519_MAPT_pairs.tsv', sep='\t', index=False)
print('MAPT per-line log2 means\n', mapt_pairs.groupby('line').log2_delta.mean().to_string())

# Each cell line is downsampled to one replicate per iteration; preserves no fake n=24 precision.
boot = []
rng = np.random.default_rng(511)
for gene in ['MAPT']:
    per_line = paired[paired.gene.eq(gene)].groupby('line').log2_delta.mean().to_numpy()
    bootstrap_chunks = []
    for _ in range(10):
        sampled = np.stack([rng.choice(per_line, size=len(per_line), replace=True) for _ in range(10000)])
        bootstrap_chunks.append(sampled.mean(axis=1))
    boot.extend(np.concatenate(bootstrap_chunks))
print('MAPT cell-line bootstrap mean delta 95% interval', np.quantile(boot,[.025,.975]).tolist())

print('Total missing proteins per condition')
for cond, sub in meta.groupby('treatment'):
    print(cond, 'n_columns', len(sub), 'n_measured_median', d[sub['column'].tolist()].notna().sum(axis=1).median())
print('LIMITATION: denatured tryptic proteomics measures abundance, not native binding, phospho-tau, CETSA, pull-down or competition.')

# Retrieve identity from saved PubChem PUG-REST result and independently parse its SMILES.
identity, _ = json.JSONDecoder().raw_decode(
    (ROOT/'analysis/sildenafil_structure_confirmation.jsonl').read_text())
properties = identity['PropertyTable']['Properties'][0]
print('PubChem identity confirmation', properties)
m = Chem.MolFromSmiles(properties['ConnectivitySMILES'])
desc = {name: func(m) for name, func in Descriptors.descList}
chemical_desc = {'formula': CalcMolFormula(m), 'MW': desc['MolWt'],
                 'cLogP': Crippen.MolLogP(m), 'TPSA': desc['TPSA'],
                 'rot_bonds': desc['NumRotatableBonds'], 'HBD': desc['NumHDonors'],
                 'HBA': desc['NumHAcceptors'], 'heavy_atoms': m.GetNumAtoms(),
                 'self_assessed': 'identity/chemical descriptors only; not binding evidence'}
json.dump(chemical_desc, open(ROOT/'analysis/sildenafil_physchem.json','w'), indent=2)
print(json.dumps(chemical_desc, indent=2))

# Archive-specific assay inventory intersection. No inference of universal nonbinding from zero assays.
for filename in ['pubchem_sildenafil_aids.json','pubchem_mapt_assay_targets.json']:
    print(filename, 'cached raw PubChem identifier-list record')
sildenafil_aids = json.load(open(ROOT/'analysis/pubchem_sildenafil_aids.json'))['InformationList']['Information'][0]['AID']
mapt_aids = json.load(open(ROOT/'analysis/pubchem_mapt_assay_targets.json'))['IdentifierList']['AID']
print('Assay ID audit', {'sildenafil_linked': len(sildenafil_aids), 'MAPT_query': len(mapt_aids),
                         'intersection': sorted(set(sildenafil_aids)&set(mapt_aids))})
print('Archive-search absence is not evidence of a universal negative or of direct nonbinding.')
