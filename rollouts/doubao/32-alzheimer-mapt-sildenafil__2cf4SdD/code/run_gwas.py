import pandas as pd, numpy as np, re, json
cols=['PUBMEDID','DISEASE/TRAIT','MAPPED_TRAIT','REGION','CHR_ID','CHR_POS','MAPPED_GENE','SNPS','SNP_ID_CURRENT','P-VALUE','OR or BETA','STUDY ACCESSION','INITIAL SAMPLE SIZE']
df = pd.read_csv('/app/data/gwas/gwas-catalog-download-associations-alt-full.tsv', sep='\t', usecols=cols, low_memory=False)
print('total association rows:', len(df))
df['p'] = pd.to_numeric(df['P-VALUE'], errors='coerce')
# gene-token match for MAPT
def has_gene(s, gene):
    if pd.isna(s): return False
    return any(tok.strip()==gene for tok in re.split(r'[;,/\-]', str(s)))
mapt_gene = df['MAPPED_GENE'].fillna('').apply(lambda s: has_gene(s,'MAPT'))
# coordinate-based locus (17q21.31 inversion region, hg38 ~43.9-46.9 Mb)
chr17 = pd.to_numeric(df['CHR_ID'], errors='coerce').eq(17)
pos = pd.to_numeric(df['CHR_POS'], errors='coerce')
locus = chr17 & pos.between(43_900_000, 46_900_000)
print('rows mapping to MAPT gene:', mapt_gene.sum(), '| rows in 17q21.31 window:', locus.sum())
sub = df[mapt_gene | locus].copy()
sub['trait_l'] = (sub['DISEASE/TRAIT'].fillna('') + ' ' + sub['MAPPED_TRAIT'].fillna('')).str.lower()
def group(t):
    if 'alzheimer' in t: return 'AD'
    if any(k in t for k in ['progressive supranuclear','corticobasal','frontotemporal','pick','tauopath','chronic traumatic encephalopathy','guam','dementia with lewy']): return 'primary_tauopathy/FTD'
    if 'parkinson' in t: return 'PD'
    return 'other'
sub['group'] = sub['trait_l'].apply(group)
sub['gws'] = sub['p'] < 5e-8
summary = sub.groupby('group').agg(rows=('p','size'), gws_rows=('gws','sum'), studies=('STUDY ACCESSION','nunique'), min_p=('p','min')).reset_index()
print('\n=== MAPT-locus associations by disease group ===')
print(summary.to_string(index=False))
ad = sub[sub.group=='AD'].sort_values('p')
print('\n=== AD associations at MAPT locus (all rows, top 15 by p) ===')
print(ad[['DISEASE/TRAIT','SNPS','MAPPED_GENE','p','OR or BETA','STUDY ACCESSION']].head(15).to_string(index=False))
print('\nAD rows total:', len(ad), '| AD gws:', int(ad.gws.sum()), '| best AD p:', ad.p.min())
tau = sub[sub.group=='primary_tauopathy/FTD'].sort_values('p')
print('\n=== primary tauopathy/FTD associations (top 12) ===')
print(tau[['DISEASE/TRAIT','SNPS','MAPPED_GENE','p','STUDY ACCESSION']].head(12).to_string(index=False))
pd_ = sub[sub.group=='PD'].sort_values('p')
print('\n=== PD associations at locus (top 8) ===')
print(pd_[['DISEASE/TRAIT','SNPS','p','STUDY ACCESSION']].head(8).to_string(index=False))
# positive controls: AD GWAS content at APOE and APP loci
ad_all = df[df['trait_l' if 'trait_l' in df else 'DISEASE/TRAIT'].astype(str).str.lower().str.contains('alzheimer', na=False)] if False else df[df['DISEASE/TRAIT'].fillna('').str.lower().str.contains('alzheimer')]
apoe = ad_all[ad_all['MAPPED_GENE'].fillna('').apply(lambda s: has_gene(s,'APOE'))]
app  = ad_all[ad_all['MAPPED_GENE'].fillna('').apply(lambda s: has_gene(s,'APP'))]
print('\n=== positive controls within AD traits ===')
print('AD rows overall:', len(ad_all), '| APOE-mapped rows:', len(apoe), 'best p', apoe.p.min(), '| APP-mapped rows:', len(app), 'best p', app.p.min())
sub.to_csv('/app/analysis/gwas_mapt_locus.tsv', sep='\t', index=False)
summary.to_csv('/app/analysis/gwas_group_summary.tsv', sep='\t', index=False)
