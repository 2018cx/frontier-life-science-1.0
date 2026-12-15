import pandas as pd, numpy as np
df = pd.read_csv('gtex/GTEx_v8_gene_median_tpm.gct.gz', sep='\t', skiprows=2)
df = df.rename(columns={'Name':'gencode','Description':'gene'})
tissues = [c for c in df.columns if c not in ('gencode','gene')]
for g in ['SLC5A2','SLC5A1']:
    row = df[df.gene==g].iloc[0]
    vals = row[tissues].astype(float).sort_values(ascending=False)
    print('='*80)
    print(g, row['gencode'], '— tissues n =', len(vals))
    print('TOP 8:')
    print(vals.head(8).to_string())
    print('Heart/Kidney/related:')
    for t in tissues:
        if any(k in t for k in ['Heart','Kidney','Liver','Pancreas','Small Intestine','Spleen','Whole Blood']):
            print(f'  {t:45s} {row[t]:>10.4f} TPM')
    nonzero = (vals>0.1).sum()
    print(f'tissues >0.1 TPM: {nonzero}/{len(vals)}; max={vals.max():.2f} ({vals.idxmax()}); median across tissues={vals.median():.4f}')
    # rank among all genes in kidney cortex and heart LV
    for t in ['Kidney - Cortex','Heart - Left Ventricle','Heart - Atrial Appendage']:
        ranks = df[t].astype(float).rank(ascending=False)
        r = int(ranks[df.gene==g].iloc[0])
        print(f'  rank in {t}: {r} of {len(df)} genes (TPM {row[t]:.4f})')
# specificity: kidney cortex vs heart LV ratio
r2 = df[df.gene=='SLC5A2'].iloc[0]; r1 = df[df.gene=='SLC5A1'].iloc[0]
print('='*80)
print('SLC5A2 kidney-cortex / heart-LV fold ratio:', round(r2['Kidney - Cortex']/max(r2['Heart - Left Ventricle'],1e-9),1))
