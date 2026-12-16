"""Build the EGFR genotype + covariate table for DepMap 24Q2 models.
Mutation calls are the raw Mutect2 calls from OmicsSomaticMutations.csv; classification
is done here from the amino-acid change only (no curated driver annotations used)."""
import pandas as pd, numpy as np, re, json, os
os.makedirs('out', exist_ok=True)

model = pd.read_csv('data/Model.csv', low_memory=False)
muts = pd.read_csv('out/depmap_mutations_selected.csv', low_memory=False)
cn    = pd.read_csv('out/depmap_cn_selected.csv')
expr  = pd.read_csv('out/depmap_expr_selected.csv')

AA = re.compile(r'^p\.([A-Z])(\d+)(?:_([A-Z])(\d+))?(delins|del|ins|dup)?([A-Za-z0-9]*)$')
def parse_pc(pc):
    if not isinstance(pc, str): return None
    m = AA.match(pc.strip())
    if not m: return None
    a1, p1, a2, p2, kind, tail = m.groups()
    return dict(a1=a1, start=int(p1), a2=a2, end=int(p2) if p2 else None,
                kind=kind or 'missense', tail=tail)

def classify_egfr(row):
    pc = parse_pc(row.get('ProteinChange'))
    vi = str(row.get('VariantInfo') or '')
    if pc is None:
        return 'other', None
    s, e = pc['start'], pc['end'] or pc['start']
    kind, tail = pc['kind'], pc['tail']
    if pc['a1'] == 'L' and s == 858 and tail == 'R' and kind == 'missense':
        return 'L858R', pc
    if pc['a1'] == 'T' and s == 790 and tail == 'M' and kind == 'missense':
        return 'T790M', pc
    if kind in ('del', 'delins') and 746 <= s <= 753 and 746 <= e <= 753:
        return 'ex19del', pc
    if kind == 'missense' and pc['a1'] == 'G' and s == 719 and tail in ('A', 'C', 'S', 'D'):
        return 'G719X', pc
    if kind == 'missense' and ((pc['a1'] == 'S' and s == 768 and tail == 'I') or
                               (pc['a1'] == 'L' and s == 861 and tail == 'Q')):
        return 'S768I/L861Q', pc
    if kind in ('ins', 'dup') and 770 <= s <= 775:
        return 'ex20ins', pc
    return 'other', pc

egfr = muts[(muts.HugoSymbol == 'EGFR') & (muts.VepImpact.isin(['HIGH', 'MODERATE']))].copy()
print('EGFR protein-altering variant rows:', len(egfr), 'models:', egfr.ModelID.nunique())
egfr[['class', 'pc']] = egfr.apply(lambda r: pd.Series(classify_egfr(r)), axis=1)
print(egfr['class'].value_counts())

rows = []
for mid, g in egfr.groupby('ModelID'):
    classes = set(g['class'])
    v = ';'.join(sorted(set(g['ProteinChange'].astype(str))))
    cls = ('ex19del' if 'ex19del' in classes else
           'L858R' if 'L858R' in classes else
           'T790M' if 'T790M' in classes else
           'other_activating' if classes & {'G719X', 'S768I/L861Q', 'ex20ins'} else 'other')
    rows.append(dict(ModelID=mid, egfr_class=cls, egfr_variants=v,
                     has_T790M='T790M' in classes, n_egfr_variants=len(g),
                     max_AF=float(g['AF'].max()), max_DP=int(g['DP'].max())))
gen = pd.DataFrame(rows)

# other oncogene genotypes (for mutual-exclusivity / context analyses)
def mut_flag(gene, name):
    s = muts[(muts.HugoSymbol == gene) & (muts.VepImpact.isin(['HIGH', 'MODERATE']))]
    return s.groupby('ModelID').size().rename(name)
extra = pd.concat([mut_flag('KRAS', 'KRAS_mut'), mut_flag('BRAF', 'BRAF_mut'),
                   mut_flag('MET', 'MET_mut'), mut_flag('ERBB2', 'ERBB2_mut'),
                   mut_flag('PIK3CA', 'PIK3CA_mut'), mut_flag('TP53', 'TP53_mut'),
                   mut_flag('KEAP1', 'KEAP1_mut'), mut_flag('STK11', 'STK11_mut'),
                   mut_flag('PTEN', 'PTEN_mut'), mut_flag('NRAS', 'NRAS_mut'),
                   mut_flag('FGFR1', 'FGFR1_mut'), mut_flag('FGFR2', 'FGFR2_mut'),
                   mut_flag('FGFR3', 'FGFR3_mut'), mut_flag('ARID1A', 'ARID1A_mut'),
                   mut_flag('AXL', 'AXL_mut')], axis=1).reset_index()

tbl = model[['ModelID', 'CellLineName', 'StrippedCellLineName', 'PatientID', 'OncotreeLineage',
             'OncotreePrimaryDisease', 'OncotreeSubtype', 'OncotreeCode', 'COSMICID',
             'SangerModelID', 'CCLEName', 'PrimaryOrMetastasis', 'EngineeredModel']].copy()
tbl = tbl.merge(gen, on='ModelID', how='left').merge(extra, on='ModelID', how='left')
tbl['egfr_class'] = tbl['egfr_class'].fillna('WT')
tbl['has_T790M'] = tbl['has_T790M'].fillna(False)
for c in [c for c in tbl.columns if c.endswith('_mut')]:
    tbl[c] = tbl[c].fillna(0).astype(int)

def col(df, gene):
    c = [x for x in df.columns if x.split(' ')[0] == gene]
    return c[0] if c else None
for df, tag in ((cn, 'cn'), (expr, 'expr')):
    g = df[['ModelID', col(df, 'EGFR')]].rename(columns={col(df, 'EGFR'): f'EGFR_{tag}'})
    tbl = tbl.merge(g, on='ModelID', how='left')
for gene in ['MET', 'ERBB2', 'KRAS', 'FGFR1', 'IGF1R', 'AXL', 'ERBB3']:
    c = col(cn, gene)
    if c: tbl = tbl.merge(cn[['ModelID', c]].rename(columns={c: f'{gene}_cn'}), on='ModelID', how='left')

crispr = pd.read_pickle('out/depmap_crispr_chronos.pkl')
cr_cols = {c.split(' ')[0]: c for c in crispr.columns}
for gene in ['EGFR', 'ERBB2', 'MET', 'KRAS', 'BRAF', 'MYC', 'PTEN', 'PLCG1', 'GRB2', 'SOS1', 'PTPN11', 'SHC1', 'GAB1', 'PIK3CA', 'AKT1', 'MAPK1', 'CDK4', 'CCND1', 'RB1', 'TP53']:
    if gene in cr_cols:
        tbl = tbl.merge(crispr[[cr_cols[gene]]].rename(columns={cr_cols[gene]: f'{gene}_chronos'}),
                        left_on='ModelID', right_index=True, how='left')
pl = pd.read_csv('out/depmap_ploidy_proxy.csv')
tbl = tbl.merge(pl, on='ModelID', how='left')
tbl['EGFR_cn_rel'] = tbl.EGFR_cn / tbl.median_abs_cn
tbl['has_crispr'] = tbl.ModelID.isin(crispr.index)
tbl.to_csv('out/genotype_table.csv', index=False)
print('genotype table', tbl.shape)
print(tbl.egfr_class.value_counts())
print()
lung = tbl[tbl.OncotreeLineage == 'Lung']
print('Lung models:', len(lung))
print(pd.crosstab(lung.OncotreeSubtype, lung.egfr_class))
print()
luad = tbl[tbl.OncotreeSubtype == 'Lung Adenocarcinoma']
print('LUAD models with CRISPR:', luad.has_crispr.sum())
print(pd.crosstab(luad.egfr_class, luad.has_crispr))
print()
print(luad[luad.egfr_class != 'WT'][['ModelID', 'CellLineName', 'egfr_class', 'egfr_variants', 'has_T790M',
                                      'EGFR_cn', 'EGFR_expr', 'EGFR_chronos', 'KRAS_mut', 'PatientID']].to_string())
