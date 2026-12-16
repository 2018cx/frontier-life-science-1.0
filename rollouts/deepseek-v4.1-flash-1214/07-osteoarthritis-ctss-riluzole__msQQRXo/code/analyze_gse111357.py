import gzip
import json
import pandas as pd
import numpy as np
from scipy import stats


ENSEMBL = {
    'CTSS': 'ENSG00000163131',
    'MMP1': 'ENSG00000196611', 'MMP3': 'ENSG00000149968',
    'MMP9': 'ENSG00000100985', 'MMP13': 'ENSG00000137745',
    'ADAMTS4': 'ENSG00000158859', 'ADAMTS5': 'ENSG00000154736',
    'CTSK': 'ENSG00000143387', 'CTSB': 'ENSG00000164733',
    'CTSL': 'ENSG00000135047', 'PLAU': 'ENSG00000122861',
    'PLAUR': 'ENSG00000011465',
    'COL2A1': 'ENSG00000139219', 'ACAN': 'ENSG00000157766',
    'COMP': 'ENSG00000105664', 'PRG4': 'ENSG00000143390',
    'SOX9': 'ENSG00000125398', 'COL10A1': 'ENSG00000123500',
    'RUNX2': 'ENSG00000124813', 'COL1A1': 'ENSG00000108821',
    'COL1A2': 'ENSG00000164692', 'COL3A1': 'ENSG00000168542',
    'FN1': 'ENSG00000115414', 'THBS2': 'ENSG00000186340',
    'IL6': 'ENSG00000136244', 'CXCL8': 'ENSG00000169429',
    'IL1B': 'ENSG00000125538', 'SPP1': 'ENSG00000118785',
    'PTPRC': 'ENSG00000081237', 'CD68': 'ENSG00000129226',
    'MKI67': 'ENSG00000148773', 'TOP2A': 'ENSG00000131747',
}

# The second line in the GEO table is a mismatched secondary annotation row;
# all actual data rows have 10 numeric OA sample columns.
df = pd.read_csv(
    '/app/data/raw/GSE111357_OA_LengthScaled_TPM.csv.gz',
    compression='gzip',
    skiprows=[1],
)
print('shape', df.shape, 'columns', df.columns.tolist())
df = df.set_index('Ensembl_Gene_ID')
df = df.apply(pd.to_numeric, errors='coerce')
present = {g: e for g, e in ENSEMBL.items() if e in df.index}
missing = {g: e for g, e in ENSEMBL.items() if e not in df.index}
print('present', len(present), 'missing', missing)

panels = {
    'ecm_degradation_broad': ['MMP1','MMP3','MMP9','MMP13','ADAMTS4','ADAMTS5',
                              'CTSK','CTSB','CTSL','PLAU','PLAUR'],
    'ecm_degradation_small': ['MMP1','MMP3','MMP13','ADAMTS4','ADAMTS5','CTSK','PLAU'],
    'inflammatory': ['IL1B','IL6','CXCL8','SPP1'],
    'cartilage_matrix': ['COL2A1','ACAN','COMP','PRG4','SOX9'],
    'fibrosis': ['COL1A1','COL1A2','COL3A1','FN1','THBS2'],
    'hypertrophy': ['COL10A1','MMP13','RUNX2'],
    'proliferation': ['MKI67','TOP2A'],
}
x = df.apply(np.log1p)
ctss = x.loc[ENSEMBL['CTSS']]
out = {
    'dataset': 'GSE111357',
    'samples': int(df.shape[1]),
    'sample_columns': df.columns.tolist(),
    'tissue': 'human osteoarthritic hip cartilage',
    'CTSS_TPM_values': [float(v) for v in df.loc[ENSEMBL['CTSS']]],
    'CTSS_TPM_median': float(np.median(df.loc[ENSEMBL['CTSS']])),
    'CTSS_TPM_range': [float(min(df.loc[ENSEMBL['CTSS']])),
                       float(max(df.loc[ENSEMBL['CTSS']]))],
    'missing_panel_genes': missing,
    'gene_correlations_with_CTSS': {},
    'module_correlations_with_CTSS': {},
}
for gene, ens in present.items():
    if gene == 'CTSS':
        continue
    y = x.loc[ens]
    rho, p = stats.spearmanr(ctss, y)
    out['gene_correlations_with_CTSS'][gene] = {'rho': float(rho), 'p_unadjusted': float(p)}
for name, gl in panels.items():
    avail = [g for g in gl if g in present]
    z = (x.loc[[present[g] for g in avail]].T - x.loc[[present[g] for g in avail]].T.mean()) / x.loc[[present[g] for g in avail]].T.std(ddof=0)
    module_score = z.mean(axis=1)
    rho, p = stats.spearmanr(ctss, module_score)
    out['module_correlations_with_CTSS'][name] = {
        'genes': avail, 'rho': float(rho), 'p_unadjusted': float(p), 'n': 10,
    }
open('/app/analysis/out/gse111357_ctss_results.json','w').write(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
