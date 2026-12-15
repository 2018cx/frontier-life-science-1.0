import sys, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,'/app/analysis/lib')
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from de import read_series_matrix, characteristics_dict, log2_if_needed, welch_test, bh
from run_ad_analysis import MAP570, collapse, NEURONAL, FOCUS

def nindex(gx, samples):
    cols=[g for g in NEURONAL if g in gx.index]
    z = gx.loc[cols, samples].apply(lambda r:(r-r.mean())/r.std(ddof=0), axis=1)
    return z.mean(axis=0)

# ---------- GSE5281 per region ----------
expr, meta = read_series_matrix('/app/data/GSE5281_series_matrix.txt.gz')
expr = log2_if_needed(expr); ch = characteristics_dict(meta)
gx = collapse(expr, MAP570); samples=[s for s in gx.columns if s in ch.index]; gx=gx[samples]; ch=ch.loc[samples]
ch['region'] = ch['Organ Region'].fillna(ch['organ region']).str.lower().str.replace('singulate','cingulate',regex=False).str.strip()
ch['disease'] = ch['Disease State'].fillna(ch['disease state']).str.lower()
ch['age_num'] = pd.to_numeric(ch['Age'].fillna(ch['age']).str.replace(' years','',regex=False), errors='coerce')
rows=[]
for reg, idx in ch.groupby('region').groups.items():
    sub = ch.loc[idx]; case = sub['disease'].str.contains('alzheimer')
    if case.sum()<4 or (~case).sum()<4: continue
    lfc,p,d = welch_test(gx.loc['MAPT', sub.index], case)
    nlfc,npp,nd = welch_test(nindex(gx, sub.index), case)
    rows.append((reg, len(sub), int(case.sum()), lfc,p,d, nlfc, npp))
reg5281 = pd.DataFrame(rows, columns=['region','n','n_ad','MAPT_lfc','MAPT_p','MAPT_d','neuronidx_lfc','neuronidx_p']).set_index('region')
print('=== GSE5281 MAPT per region (LCM neurons) ===')
print(reg5281.round(4).to_string())
reg5281.to_csv('/app/analysis/gse5281_region_mapt.tsv', sep='\t')

# ---------- GSE48350 bulk: group + Braak progression + adjustment ----------
expr, meta = read_series_matrix('/app/data/GSE48350_series_matrix.txt.gz')
expr = log2_if_needed(expr); ch = characteristics_dict(meta)
gx = collapse(expr, MAP570); samples=[s for s in gx.columns if s in ch.index]; gx=gx[samples]; ch=ch.loc[samples]
print('\nGSE48350 columns:', [c for c in ch.columns])
ch['region']=ch['brain region'].str.lower().str.replace('post-central','postcentral',regex=False).str.strip()
# disease label: infer from title/source; inspect unique labels first
print('title examples:', ch['title'].head(8).tolist())
print('source examples:', ch['source_name_ch1'].unique()[:8])
ch.to_csv('/app/analysis/gse48350_coldata.tsv', sep='\t')
