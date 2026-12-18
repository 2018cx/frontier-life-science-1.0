import pandas as pd,numpy as np
from pathlib import Path
out=Path('/app/analysis/outputs')
a=pd.read_csv(out/'full_GLS_Braak.tsv',sep='\t')
assert len(a)==2 and (a.adjusted_slope<0).all() and np.allclose(a.two_probe_BH_q,.5734100825706061)
r=pd.read_csv(out/'reversal_scores.tsv',sep='\t');q=r[r.drug.astype(str).str.lower().eq('crizotinib')].set_index('experiment')
assert sum(r.experiment.eq('PF003'))==7
b=pd.read_csv(out/'GSE29652_final.tsv',sep='\t');b=b[b.gene=='GLS']
assert len(b)==8
assert len(pd.read_csv(out/'GSE138852_AD_tests.tsv',sep='\t').query("cell_type=='astro' & gene=='GLS'"))==1
import json
s=json.load(out.joinpath('GLS_ligand_chemical_comparison.json').open());assert len(s)==30;assert round(max(z['tanimoto'] for z in s),4)==.1098
summary=json.loads(Path('/app/analysis/outputs/report_evidence_summary.json').read_text())
expected_reversal=r[r.drug.astype(str).str.lower().eq('crizotinib')].reset_index(drop=True)
saved_reversal=pd.DataFrame(summary['reversal'])
for column in ['n_genes','spearman','reversal_score','permutation_p','GLS_log2FC']:
	pd.testing.assert_series_equal(saved_reversal[column],expected_reversal[column],check_names=False)
print('FINAL_VERIFY: two-probe full-matrix model, 6 reversal contrasts, 8 astrocyte probes, 30 structural comparisons')
