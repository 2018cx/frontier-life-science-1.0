"""Reduce the large DepMap 24Q2 tables to the slices needed for the EGFR analysis."""
import pandas as pd, numpy as np, json, sys, os
GENES=['EGFR','ERBB2','MET','KRAS','BRAF','ALK','PIK3CA','TP53','KEAP1','STK11','PTEN','RB1','ARID1A','SMAD4','MYC','CDKN2A','NRAS','HRAS','FGFR1','FGFR2','FGFR3','IGF1R','AXL','ERBB3']
out={}
# ---- mutations ----
muts=[]
for chunk in pd.read_csv('data/OmicsSomaticMutations.csv', chunksize=200000, low_memory=False):
    sub=chunk[chunk['HugoSymbol'].isin(GENES)]
    if len(sub): muts.append(sub)
mut=pd.concat(muts, ignore_index=True)
keep=['ModelID','HugoSymbol','Chrom','Pos','Ref','Alt','VariantType','VariantInfo','DNAChange','ProteinChange',
      'MolecularConsequence','VepImpact','AF','DP','RefCount','AltCount','UniprotID','EnsemblFeatureID','VepManeSelect']
mut=mut[[c for c in keep if c in mut.columns]]
mut.to_csv('out/depmap_mutations_selected.csv', index=False)
print('mutations rows', len(mut), 'EGFR rows', (mut.HugoSymbol=='EGFR').sum(), 'models with EGFR mut', mut[mut.HugoSymbol=='EGFR'].ModelID.nunique())
# ---- copy number / expression: only the columns we need ----
def grab(path, tag):
    hdr=pd.read_csv(path, nrows=0).columns.tolist()
    cols=[c for c in hdr if c.split(' ')[0] in GENES]
    df=pd.read_csv(path, usecols=[hdr[0]]+cols, low_memory=False)
    df=df.rename(columns={hdr[0]:'ModelID'})
    df.to_csv(f'out/depmap_{tag}_selected.csv', index=False)
    print(tag, df.shape, 'cols', cols[:6])
    return df
# absolute copy number (PureCN); also compute a per-model genome-wide median as a ploidy proxy
acn=pd.read_csv('data/OmicsAbsoluteCNGene.csv', low_memory=False)
acn=acn.rename(columns={acn.columns[0]:'ModelID'})
med=acn.drop(columns=['ModelID']).median(axis=1)
ploidy=pd.DataFrame({'ModelID':acn.ModelID, 'median_abs_cn':med})
cols=[c for c in acn.columns if c.split(' ')[0] in GENES]
cn=acn[['ModelID']+cols].copy()
cn.to_csv('out/depmap_cn_selected.csv', index=False)
ploidy.to_csv('out/depmap_ploidy_proxy.csv', index=False)
print('absolute CN', cn.shape, 'ploidy proxy median range', med.min(), med.max())
grab('data/OmicsExpressionProteinCodingGenesTPMLogp1.csv','expr')
# ---- CRISPR gene effect (all genes, float32) ----
crispr=pd.read_csv('data/CRISPRGeneEffect.csv', index_col=0, low_memory=False).astype(np.float32)
crispr.to_pickle('out/depmap_crispr_chronos.pkl')
print('crispr', crispr.shape)
