#!/usr/bin/env python3
"""Reproduce all quantitative analyses reported in /app/proof/report.md."""
import json, re, gzip, pathlib
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, fisher_exact, chi2, ttest_ind
from statsmodels.stats.multitest import multipletests
from Bio.PDB import MMCIFParser, NeighborSearch
from scipy.spatial.distance import cdist

DATA = pathlib.Path('/app/analysis/data')
OUT = pathlib.Path('/app/analysis/out'); OUT.mkdir(parents=True, exist_ok=True)
summary = {}

# ---------- helpers ----------
def er_label(s):
    if pd.isna(s): return None
    s = str(s)
    if s.startswith('ER-'): return False
    if ('ER+' in s) or ('ER, PR+' in s) or s == 'ER+': return True
    if s.startswith('HER2') or ('TNBC' in s) or ('HER2 Amp' in s): return False
    return None

def logrank(time, event, group):
    T = np.asarray(time, float); E = np.asarray(event, float); G = np.asarray(group, bool)
    keep = ~(np.isnan(T) | np.isnan(E))
    T, E, G = T[keep], E[keep], G[keep]
    obs = np.array([E[G].sum(), E[~G].sum()])
    exp = np.zeros(2); var = 0.0
    for ti in np.unique(T[E == 1]):
        at = T >= ti
        ng = G[at].sum(); n0 = (~G[at]).sum()
        dg = ((E == 1) & (T == ti)).sum()
        d1 = ((E == 1) & (T == ti) & G).sum()
        e1 = dg * ng / (ng + n0)
        exp += [e1, dg - e1]
        var += dg * (ng/(ng+n0)) * (1-ng/(ng+n0)) * ((ng+n0-dg)/max(ng+n0-1, 1))
    chi = (obs[0]-exp[0])**2 / var
    return {'n': int(len(T)), 'events': int(E.sum()), 'high_n': int(G.sum()),
            'observed_high': int(obs[0]), 'expected_high': float(exp[0]),
            'chi2': float(chi), 'p': float(chi2.sf(chi, 1))}

# ---------- 1. DepMap 24Q4 ----------
ge_path = DATA/'CRISPRGeneEffect.csv'
header = pd.read_csv(ge_path, nrows=0).columns.tolist()
idcol = header[0]
ge = pd.read_csv(ge_path, usecols=[idcol, 'PRMT5 (10419)', 'RB1 (5925)', 'ESR1 (2099)'])
ge = ge.rename(columns={idcol:'ModelID', 'PRMT5 (10419)':'PRMT5_eff', 'RB1 (5925)':'RB1_eff', 'ESR1 (2099)':'ESR1_eff'})
model = pd.read_csv(DATA/'Model.csv')
breast = model[model.OncotreeLineage == 'Breast'].copy()
breast['ERpos'] = breast.ModelSubtypeFeatures.map(er_label)
bx = breast.merge(ge, on='ModelID', how='inner')
bx = bx.merge(pd.read_csv(DATA/'OmicsSomaticMutationsMatrixDamaging.csv',
                          usecols=[idcol, 'RB1 (5925)']).rename(columns={idcol:'ModelID','RB1 (5925)':'RB1_dam'}), on='ModelID', how='left')
# CCLE copy-number calls mapped to DepMap IDs
ccle_clin = pd.DataFrame(json.load(open(DATA/'ccle/clinical.json')))
ccle_piv = ccle_clin.pivot_table(index='sampleId', columns='clinicalAttributeId', values='value', aggfunc='first')
sample_to_dep = ccle_clin[ccle_clin.clinicalAttributeId == 'DEPMAPID'].drop_duplicates('sampleId').set_index('sampleId').value
cna = pd.DataFrame(json.load(open(DATA/'ccle/cna.json')))
cna['value'] = pd.to_numeric(cna.value, errors='coerce')
cdna = cna.assign(dep=cna.sampleId.map(sample_to_dep)).groupby('dep').value.min()
bx['RB1_cna'] = bx.ModelID.map(cdna)
# genome-wide RB1-deep-deletion contrast in breast lines with CRISPR
full_ge = pd.read_csv(ge_path, index_col=0)
B = full_ge.loc[full_ge.index.intersection(bx.ModelID)].copy()
B['RB1deepdel'] = B.index.isin(set(cdna[cdna <= -2].index))
a = B[B.RB1deepdel].drop(columns='RB1deepdel').to_numpy(float)
c = B[~B.RB1deepdel].drop(columns='RB1deepdel').to_numpy(float)
diff = np.nanmean(a, axis=0) - np.nanmean(c, axis=0)
p = ttest_ind(a, c, axis=0, equal_var=False, nan_policy='omit').pvalue
q = multipletests(p, method='fdr_bh')[1]
res = pd.DataFrame({'gene':B.columns.drop('RB1deepdel'), 'diff':diff, 'p':p, 'padj':q})
res['absdiff'] = res['diff'].abs()
pr = res[res.gene == 'PRMT5 (10419)'].iloc[0]
er_pos = bx[bx.ERpos == True].PRMT5_eff
er_neg = bx[bx.ERpos == False].PRMT5_eff
# sensitivity remove documented MCF7 derivative KPL-1
sx = bx[~bx.CellLineName.isin(['KPL-1'])]
# Per-line percentile of PRMT5 dependency among all measured genes
bpos = full_ge.loc[full_ge.index.intersection(bx.ModelID)]
prmt5_percentile = bpos.rank(axis=1, pct=True)['PRMT5 (10419)']
summary['depmap'] = {
    'n_breast_all': int(len(breast)), 'n_breast_crispr': int(len(bx)),
    'n_breast_prmt5_top5pct': int((prmt5_percentile <= .05).sum()),
    'prmt5_breast_median': float(bx.PRMT5_eff.median()),
    'prmt5_all_lines_median': float(ge.PRMT5_eff.median()),
    'prmt5_global_rank_pct_of_breast_median': float((ge.PRMT5_eff <= bx.PRMT5_eff.median()).mean()*100),
    'er_pos_n': int(len(er_pos)), 'er_neg_n': int(len(er_neg)),
    'er_pos_median': float(er_pos.median()), 'er_neg_median': float(er_neg.median()),
    'er_mw_p': float(mannwhitneyu(er_pos, er_neg).pvalue),
    'er_pos_median_no_KPL1': float(sx[sx.ERpos == True].PRMT5_eff.median()),
    'n_er_pos_RB1deepdel_crispr': int(((bx.ERpos == True) & (bx.RB1_cna <= -2)).sum()),
    'rb1deepdel_n': int(B.RB1deepdel.sum()),
    'rb1deepdel_prmt5_diff': float(pr['diff']),
    'rb1deepdel_prmt5_p': float(pr['p']),
    'rb1deepdel_prmt5_padj': float(pr['padj']),
    'rb1deepdel_prmt5_absdiff_rank': int(res.absdiff.rank(ascending=False).loc[pr.name]),
    'rb1deepdel_total_genes': int(len(res)),
    'rb1deepdel_prmt5_med_del': float(np.nanmedian(a[:, list(B.columns.drop('RB1deepdel')).index('PRMT5 (10419)')])),
    'rb1deepdel_prmt5_med_wt': float(np.nanmedian(c[:, list(B.columns.drop('RB1deepdel')).index('PRMT5 (10419)')])),
    'prmt5_rb1_eff_spearman': float(spearmanr(bx.PRMT5_eff, bx.RB1_eff).statistic),
    'prmt5_rb1_eff_p': float(spearmanr(bx.PRMT5_eff, bx.RB1_eff).pvalue),
    'breast_rank_among_30_lineages': int(ge.merge(model[['ModelID','OncotreeLineage']], on='ModelID').groupby('OncotreeLineage').PRMT5_eff.median().rank().loc['Breast']),
}
bx[['ModelID','CellLineName','ModelSubtypeFeatures','ERpos','PRMT5_eff','RB1_eff','RB1_dam','RB1_cna']].to_csv(OUT/'depmap_breast_prmt5.csv', index=False)
# positive control: MTAP deep deletion
cm = pd.DataFrame(json.load(open(DATA/'ccle/cna_mtap.json')))
cm['value'] = pd.to_numeric(cm.value, errors='coerce'); cm['dep'] = cm.sampleId.map(sample_to_dep)
cmw = cm.pivot_table(index='dep', columns='entrezGeneId', values='value', aggfunc='min')
mt = bx.merge(cmw[[4507]], left_on='ModelID', right_index=True, how='inner')
mt['MTAPdel'] = mt[4507] <= -2
summary['depmap']['mtapdel_control_n_del'] = int(mt.MTAPdel.sum())
summary['depmap']['mtapdel_control_n_wt'] = int((~mt.MTAPdel).sum())
summary['depmap']['mtapdel_control_median_del'] = float(mt[mt.MTAPdel].PRMT5_eff.median())
summary['depmap']['mtapdel_control_median_wt'] = float(mt[~mt.MTAPdel].PRMT5_eff.median())
summary['depmap']['mtapdel_control_mw_p'] = float(mannwhitneyu(mt[mt.MTAPdel].PRMT5_eff, mt[~mt.MTAPdel].PRMT5_eff).pvalue)

# ---------- 2. PRISM 24Q2 primary screen ----------
hdr = open(DATA/'PRISM_header.csv').read().strip().split(',')
row = open(DATA/'PRISM_GSK3326595_row.csv').read().strip().split(',')
prism = pd.Series(row[1:], index=hdr[1:], dtype=str).replace('', np.nan).astype(float).rename('response_2p5uM_LFC')
meta = pd.read_csv(DATA/'Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv')
meta = meta[meta.screen == 'REP1M'].drop_duplicates('depmap_id').set_index('depmap_id')
prism = prism.reindex(meta.index).to_frame().join(meta[['ccle_name']]).dropna()
bclin = ccle_piv[ccle_piv.CANCER_TYPE == 'Breast Cancer'].copy()
bclin['depmap_id'] = bclin.DEPMAPID
pdrug = prism.merge(bclin[['depmap_id','LINEAGE_SUB_SUBTYPE','NAME']], on='depmap_id', how='inner')
pdrug['ERpos'] = pdrug.LINEAGE_SUB_SUBTYPE.fillna('').str.contains('ERpos')
rb1_mut = pd.DataFrame(json.load(open(DATA/'ccle/rb1_mut.json')))
short = lambda x: x.str.replace('_BREAST', '', regex=False)
rb1del_names = set(short(cna[cna.value <= -2].sampleId))
rb1mut_names = set(short(rb1_mut.sampleId))
pdrug['RB1_alt'] = short(pdrug.ccle_name).isin(rb1del_names | rb1mut_names)
# expression from CCLE Broad 2019 cBioPortal archive
crna = pd.DataFrame(json.load(open(DATA/'ccle/rna.json')))
crna['value'] = pd.to_numeric(crna.value, errors='coerce')
crp = crna.pivot_table(index='sampleId', columns='entrezGeneId', values='value', aggfunc='mean')
crp['depmap_id'] = crp.index.map(sample_to_dep)
crp = crp.reset_index(drop=True).drop_duplicates('depmap_id').set_index('depmap_id')
pdrug = pdrug.join(crp[[10419,2099,5925]].rename(columns={10419:'PRMT5_expr',2099:'ESR1_expr',5925:'RB1_expr'}), on='depmap_id')
pdrug.to_csv(OUT/'PRISM24Q2_GSK3326595_breast.csv', index=False)
er_dr = pdrug[pdrug.ERpos].response_2p5uM_LFC
noner_dr = pdrug[(~pdrug.ERpos) & pdrug.LINEAGE_SUB_SUBTYPE.notna()].response_2p5uM_LFC
summary['prism'] = {
    'n_breast': int(len(pdrug)), 'er_pos_n': int(pdrug.ERpos.sum()),
    'er_pos_median': float(er_dr.median()), 'er_neg_median': float(noner_dr.median()),
    'er_mw_p': float(mannwhitneyu(er_dr, noner_dr).pvalue),
    'n_er_pos_rb1_alt': int((pdrug.ERpos & pdrug.RB1_alt).sum()),
    'rb1_alt_vs_wt_mw_p': float(mannwhitneyu(pdrug[pdrug.RB1_alt].response_2p5uM_LFC,
                                             pdrug[~pdrug.RB1_alt].response_2p5uM_LFC).pvalue),
    'prmt5_expr_vs_response_spearman': float(spearmanr(pdrug.PRMT5_expr, pdrug.response_2p5uM_LFC, nan_policy='omit').statistic),
    'prmt5_expr_vs_response_p': float(spearmanr(pdrug.PRMT5_expr, pdrug.response_2p5uM_LFC, nan_policy='omit').pvalue),
}

# TCGA PanCan clinical format variation
pan_raw = pd.DataFrame(json.load(open(DATA/'brca_tcga_pan_can_atlas_2018_clinical.json')))
if len(pan_raw) and 'OS_MONTHS' not in set(pan_raw.get('clinicalAttributeId', [])):
    pass
# ---------- 3. TCGA tumor data ----------
rna = pd.DataFrame(json.load(open(DATA/'brca_tcga_rna.json')))
rna['value'] = pd.to_numeric(rna.value, errors='coerce')
rp = rna.pivot_table(index='patientId', columns='entrezGeneId', values='value', aggfunc='mean')
pub = pd.DataFrame(json.load(open(DATA/'brca_tcga_pub_clinical.json')))
cl = pub.pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first')
pan = pd.DataFrame(json.load(open(DATA/'pancan_clinical_fetch.json')))
pp = pan.pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first')
gistic = pd.DataFrame(json.load(open(DATA/'brca_tcga_pan_can_atlas_2018_gistic_brca_tcga_pan_can_atlas_2018_all.json')))
gistic['value'] = pd.to_numeric(gistic.value, errors='coerce')
mut = pd.DataFrame(json.load(open(DATA/'brca_tcga_pancan_rb1_mut.json')))
alt_patients = set(gistic[gistic.value <= -2].patientId.str[:12]) | set(mut.patientId.str[:12])
d = rp.join(cl[['ER_STATUS','PR_STATUS','HER2_STATUS']]).join(pp)
d['PRMT5'] = d[10419]; d['RB1_alt'] = d.index.isin(alt_patients)
e = d[d.ER_STATUS.isin(['Positive','Negative'])].copy()
e['ERpos'] = e.ER_STATUS == 'Positive'
ct = pd.crosstab(e.ERpos, e.RB1_alt)
fisher_stat, fisher_p = fisher_exact(ct)
erp = d[d.ER_STATUS == 'Positive'].copy()
erprm = erp
summary['tcga'] = {
    'n_expr': int(len(d)), 'n_er_tested': int(len(e)),
    'prmt5_erpos_median': float(e[e.ERpos][10419].median()),
    'prmt5_erneg_median': float(e[~e.ERpos][10419].median()),
    'prmt5_er_mw_p': float(mannwhitneyu(e[e.ERpos][10419], e[~e.ERpos][10419]).pvalue),
    'rb1_alt_erneg': int(ct.loc[False, True]), 'rb1_alt_erpos': int(ct.loc[True, True]),
    'rb1_alt_erpos_fisher_or': float(fisher_stat), 'rb1_alt_erpos_fisher_p': float(fisher_p),
    'erpos_rb1_alt_n': int(erprm.RB1_alt.sum()),
    'erpos_prmt5_by_rb1_alt_p': float(mannwhitneyu(erprm[erprm.RB1_alt].PRMT5, erprm[~erprm.RB1_alt].PRMT5).pvalue),
    'erpos_prmt5_rb1_expression_spearman': float(spearmanr(erprm.PRMT5, erprm[5925], nan_policy='omit').statistic),
    'erpos_prmt5_rb1_expression_p': float(spearmanr(erprm.PRMT5, erprm[5925], nan_policy='omit').pvalue),
    'erpos_prmt5_esr1_spearman': float(spearmanr(erprm.PRMT5, erprm[2099], nan_policy='omit').statistic),
    'erpos_prmt5_esr1_p': float(spearmanr(erprm.PRMT5, erprm[2099], nan_policy='omit').pvalue),
}
for endpoint in ['OS','PFS']:
    time = pd.to_numeric(erprm[endpoint+'_MONTHS'], errors='coerce')
    event = erprm[endpoint+'_STATUS'].fillna('').str.startswith('1:').astype(int)
    group = erprm.PRMT5 > erprm.PRMT5.median()
    summary['tcga'][endpoint] = logrank(time, event, group)

# ---------- 4. GEO GSE236498/236499 raw counts ----------
bm = pd.read_csv(DATA/'biomart_refseq_mrna.tsv', sep='\t').dropna(subset=['RefSeq mRNA ID','HGNC symbol'])
refmap = {re.sub(r'\.\d+$', '', k):v for k,v in zip(bm['RefSeq mRNA ID'], bm['HGNC symbol'])}
gdir = DATA/'geo236'
def load_counts(fn):
    d = {}; total = 0
    with gzip.open(gdir/fn, 'rt') as f:
        for line in f:
            if line.startswith('N_'): continue
            a = line.rstrip().split('\t'); v = int(a[1]); total += v
            symbol = refmap.get(re.sub(r'\.\d+$', '', a[0]))
            if symbol: d[symbol] = d.get(symbol, 0) + v
    return d, total

def geo_de(A, B):
    D = {f:load_counts(f) for f in A+B}
    genes = sorted(set.intersection(*(set(D[f][0]) for f in A+B)))
    out = []
    for g in genes:
        a = np.array([np.log2(D[f][0].get(g,0)/D[f][1]*1e6 + 1) for f in A])
        b = np.array([np.log2(D[f][0].get(g,0)/D[f][1]*1e6 + 1) for f in B])
        if np.var(a)+np.var(b) == 0: continue
        out.append((g, float(b.mean()-a.mean()), float(ttest_ind(b,a,equal_var=False).pvalue), float(a.mean()), float(b.mean())))
    df = pd.DataFrame(out, columns=['gene','log2FC','p','mean_control','mean_perturbed'])
    df['padj'] = multipletests(df.p, method='fdr_bh')[1]
    return df.set_index('gene').sort_values('log2FC')

geo = {}
for cell in ['MCF-7','T47D']:
    wt = geo_de([f'{cell}_WT{i}_gene_counts.txt.gz' for i in [1,2,3]],
                [f'{cell}_RBKO{i}_gene_counts.txt.gz' for i in [1,2,3]])
    si = geo_de([f'{cell}_RBKO_siNG{i}_gene_counts.txt.gz' for i in [1,2,3]],
                [f'{cell}_RBKO_siPRMT5_{i}_gene_counts.txt.gz' for i in [1,2,3]])
    wt.to_csv(OUT/f'GEO236498_{cell}_RBKOvsWT.csv')
    si.to_csv(OUT/f'GEO236499_{cell}_siPRMT5vsNG.csv')
    joint = wt[['log2FC']].join(si[['log2FC']], lsuffix='_RBKO', rsuffix='_siPRMT5').dropna()
    rho = spearmanr(joint.log2FC_RBKO, joint.log2FC_siPRMT5)
    # Verify PRMT5 transcript coverage in all raw samples
    prmt5_vals = []
    for fn in sorted(p.name for p in gdir.glob('*')):
        with gzip.open(gdir/fn,'rt') as fh:
            for line in fh:
                if line.startswith('N_'): continue
                a = line.rstrip().split('\t')
                if refmap.get(re.sub(r'\.\d+$','',a[0])) == 'PRMT5':
                    prmt5_vals.append(int(a[1]))
    geo[cell] = {
        'RB1_WTvsRBKO_log2FC': float(wt.loc['RB1','log2FC']) if 'RB1' in wt.index else None,
        'RB1_WTvsRBKO_padj': float(wt.loc['RB1','padj']) if 'RB1' in wt.index else None,
        'WTvsRBKO_sig_n': int(((wt.padj < .05) & (wt.log2FC.abs() > 1)).sum()),
        'siPRMT5_vs_siNG_sig_n': int(((si.padj < .05) & (si.log2FC.abs() > 1)).sum()),
        'MYC_log2FC': float(si.loc['MYC','log2FC']) if 'MYC' in si.index else None,
        'MYC_padj': float(si.loc['MYC','padj']) if 'MYC' in si.index else None,
        'CCNB2_log2FC': float(si.loc['CCNB2','log2FC']) if 'CCNB2' in si.index else None,
        'CCNB2_padj': float(si.loc['CCNB2','padj']) if 'CCNB2' in si.index else None,
        'rho_RBKO_vs_siPRMT5': float(rho.statistic), 'rho_p': float(rho.pvalue),
        'PRMT5_transcript_row_sum_all_24_samples': int(sum(prmt5_vals)),
    }
summary['geo'] = geo

# ---------- 5. Structure 9MGL / 8VEO ----------
def contacts(cif, ligand, cutoff=4.0):
    structure = MMCIFParser(QUIET=True).get_structure(cif, str(DATA/cif))[0]
    lig = next(r for r in structure['A'] if r.resname == ligand)
    prot = [r for ch in structure for r in ch if r.id[0] == ' ']
    ns = NeighborSearch([a for r in prot for a in r if a.element != 'H'])
    out = {}
    for a in lig:
        if a.element == 'H': continue
        for rr in ns.search(a.coord, cutoff, 'R'):
            for b in rr:
                if b.element == 'H': continue
                key = (rr.get_parent().id, int(rr.id[1]), rr.resname)
                d = float(((a.coord-b.coord)**2).sum()**.5)
                out[key] = min(out.get(key, 999.0), d)
    return structure, lig, out

s9, lig9, c9 = contacts('9MGL.cif', 'A1BLM')
s8, lig8, c8 = contacts('8VEO.cif', 'MTA')
mta9 = next(r for r in s9['A'] if r.resname == 'MTA')
min_lmta = float(cdist([a.coord for a in lig9 if a.element!='H'], [a.coord for a in mta9 if a.element!='H']).min())
pairs_lmta_lt4 = int((cdist([a.coord for a in lig9 if a.element!='H'], [a.coord for a in mta9 if a.element!='H']) < 4).sum())
summary['structure'] = {
    '9MGL_ligand_heavy_atoms': int(sum(a.element!='H' for a in lig9)),
    '9MGL_ligand_mean_B': float(np.mean([a.bfactor for a in lig9 if a.element!='H'])),
    '9MGL_MTA_mean_B': float(np.mean([a.bfactor for a in mta9 if a.element!='H'])),
    '9MGL_ligand_occupancy_values': sorted(set(float(a.occupancy) for a in lig9)),
    '9MGL_num_contacts_lt4A': int(len(c9)),
    '9MGL_contacts': [{'chain':k[0], 'resnum':k[1], 'resname':k[2], 'min_dist_A':round(v,2)} for k,v in sorted(c9.items(), key=lambda x:x[1])],
    '8VEO_MTA_contacts': [{'chain':k[0], 'resnum':k[1], 'resname':k[2], 'min_dist_A':round(v,2)} for k,v in sorted(c8.items(), key=lambda x:x[1])],
    'shared_PRMT5_contacts': [list(k) for k in sorted(set(c9)&set(c8))],
    'ligand_to_MTA_min_heavy_atom_distance_A': min_lmta,
    'ligand_to_MTA_heavy_atom_pairs_lt4A': pairs_lmta_lt4,
}

# ---------- 6. PubChem target-matched assay summary ----------
pa = pd.read_csv(OUT/'pubchem_prmt5_assay_summary.csv', dtype=str)
quant = pa[pa['Target Accession']=='O14744'].copy()
quant['value_uM'] = pd.to_numeric(quant['Activity Value [uM]'], errors='coerce')
quant = quant[quant.value_uM.notna()].copy()
summary['pubchem'] = {
    'target_matched_quantified_rows': int(len(quant)),
    'unique_aids': int(quant.AID.nunique()),
    'min_uM': float(quant.value_uM.min()), 'median_uM': float(quant.value_uM.median()), 'max_uM': float(quant.value_uM.max()),
    'AID_2220416_uM': float(quant[quant.AID=='2220416'].value_uM.iloc[0]),
    'AID_1530644_uM': float(quant[quant.AID=='1530644'].value_uM.iloc[0]),
    'AID_2156107_uM': float(quant[quant.AID=='2156107'].value_uM.iloc[0]),
    'MCF7_SDMA_AID_2156429_uM': float(quant[quant.AID=='2156429'].value_uM.iloc[0]),
    'ZR751_SDMA_AID_2156435_uM': float(quant[quant.AID=='2156435'].value_uM.iloc[0]),
}

with open(OUT/'summary.json','w') as fh:
    json.dump(summary, fh, indent=2)
print(json.dumps(summary, indent=2))
