import sys, json, gzip, numpy as np, pandas as pd
sys.path.insert(0, '/app/analysis/crispr')
from crispr_lib import run, reference, REF
RAW = '/app/data/raw/'; OUT = '/app/analysis/tables/'
summ = {}
def show(name, res, ctrl_desc, extra=()):
    r = reference(res, extra)
    r = r.assign(gene=r.index, contrast=name, control=ctrl_desc)
    summ[name] = r
    ess = res[res.index.str.match(r'^RP[LS]\d')]
    import crispr_lib as _cl
    print(f'\n### {name}  (genes={len(res)}; control={ctrl_desc}; guide filter={getattr(_cl, "LAST_FILTER", None)}; NTC kept={len(nl)}; NTC LFC mean={np.nanmean(nl):.2f} sd={np.nanstd(nl):.2f})')
    print(f'mean score of {len(ess)} ribosomal-protein genes (essentiality control): {ess.score.mean():.2f}; '
          f'AAK1 rank {int(res.loc["AAK1","rank"])}/{len(res)}' if 'AAK1' in res.index else 'AAK1 absent')
    print(r[['n_guides','score','z','p_z','fdr_z','p_rra','fdr_rra','rank']].round(4).to_string())

# A. GSE158298  GeCKOv2 Huh7.5-ACE2 ---------------------------------------------------------
a = {}
for f, tag in [('GSM4796722_GeckoV2plasmid','plasmid'),('GSM4796723_PreInfection','pre'),('GSM4796724_SARS2MOI001','moi001'),('GSM4796725_SARS2MOI03','moi03')]:
    d = pd.read_csv(RAW+'GSE158298/'+f+'.counts.txt.gz', sep='\t', header=None, names=['sg', tag], index_col='sg')
    a[tag] = d[tag]
A = pd.DataFrame(a)
gA = A.index.str.replace(r'^HGLib[AB]_\d+_', '', regex=True)
ntcA = gA.str.startswith('NonTargeting')
gA = gA.str.replace(r'NonTargetingControlGuideForHuman_\d+$', 'NTC', regex=True)
for tr, ct, nm in [(['moi001'], ['pre'], 'A_Huh7.5-ACE2_GeCKOv2_MOI0.01_vs_PreInfection'), (['moi03'], ['pre'], 'A_Huh7.5-ACE2_GeCKOv2_MOI0.3_vs_PreInfection')]:
    res, lfc, nl = run(A, gA, ntcA, tr, ct)
    show(nm, res, 'pre-infection cells, NTC = NonTargetingControlGuideForHuman')
    lfc.rename('lfc').to_csv(OUT+f'sgRNA_lfc_{nm}.txt.gz', compression='gzip')
    res.to_csv(OUT+f'gene_{nm}.txt.gz', compression='gzip')

# B. GSE162038 Brunello Huh7.5 --------------------------------------------------------------
B = pd.read_csv(RAW+'GSE162038_all.count.txt.gz', sep='\t', index_col=0)
gB = B.Gene.values; ntcB = pd.Series(gB).str.startswith('Non-Targeting').values; C = B.drop(columns='Gene')
for tr, ct, nm in [( [c for c in C if 'Huh75_33C_SARS-CoV2' in c], ['Brunello_Huh75_Day0','Brunello_Huh75_Mock_A','Brunello_Huh75_Mock_B','Brunello_Huh75_Mock_C'], 'B_Huh7.5_Brunello_SARS-CoV-2_33C_vs_Day0+Mock'),
                   ( [c for c in C if 'Huh75_37C_SARS-CoV2' in c], ['Brunello_Huh75_Day0','Brunello_Huh75_Mock_A','Brunello_Huh75_Mock_B','Brunello_Huh75_Mock_C'], 'B_Huh7.5_Brunello_SARS-CoV-2_37C_vs_Day0+Mock')]:
    res, lfc, nl = run(C, gB, ntcB, tr, ct)
    show(nm, res, 'Day0 + Mock, NTC = NonTargetControl (n=%d)' % ntcB.sum())
    lfc.rename('lfc').to_csv(OUT+f'sgRNA_lfc_{nm}.txt.gz', compression='gzip'); res.to_csv(OUT+f'gene_{nm}.txt.gz', compression='gzip')
# other coronaviruses, same cells, as specificity comparators
spec = []
for virus in ['NL63','OC43','SARS-CoV','229E']:
    tr = [c for c in C if f'Huh75_33C_{virus}_' in c]
    res, lfc, nl = run(C, gB, ntcB, tr, ['Brunello_Huh75_Day0','Brunello_Huh75_Mock_A','Brunello_Huh75_Mock_B','Brunello_Huh75_Mock_C'])
    spec.append((virus, res.score.get('AAK1', np.nan), int(res['rank'].get('AAK1', -1)), len(res), res.score.get('ACE2', np.nan), res.score.get('CTSL', np.nan)))
print('\nB: AAK1 in other coronaviruses (Huh7.5, 33C):'); print(pd.DataFrame(spec, columns=['virus','AAK1_score','AAK1_rank','n_genes','ACE2_score','CTSL_score']).to_string())
pd.DataFrame(spec, columns=['virus','AAK1_score','AAK1_rank','n_genes','ACE2_score','CTSL_score']).to_csv(OUT+'B_other_coronaviruses_AAK1.csv', index=False)

# C. GSE178699  Vero / HuH7 / CALU3 / CACO2 / HEK293A ----------------------------------------
D = pd.read_csv(RAW+'GSE178699_covid_screens_readCounts.txt.gz', sep='\t', index_col=0)
gD = D.GENE.values; ntcD = gD == 'EGFP'; DC = D.drop(columns=['GENE_CLONE','GENE'])
print('\nGSE178699 columns:', list(DC.columns))
Csets = {
 'C_Vero_SARS_IC90_vs_T0': (['VERO.T16A.SARS.IC90','VERO.T16B.SARS.IC90','VERO.T16C.SARS.IC90'], ['VERO.T0'], ['VERO.T7A','VERO.T7B','VERO.T7C']),
 'C_HuH7_SARS2_vs_T0': (['HuH7.T15A.SARS2','HuH7.T15B.SARS2','HuH7.T15C.SARS2'], ['HuH7.T0'], ['HuH7.T14A','HuH7.T14B','HuH7.T14C']),
 'C_CALU3_SARS_lowMOI_vs_T0': (['CALU3.T43A.lowMOI.SARS','CALU3.T43B.lowMOI.SARS','CALU3.T43C.lowMOI.SARS'], ['CALU3.T0'], ['CALU3.T25A','CALU3.T25B','CALU3.T25C']),
 'C_CACO2_SARS_MOI10_vs_T0': (['CACO2.T37A.MOI10','CACO2.T37B.MOI10','CACO2.T37C.MOI10'], ['CACO2.T0'], ['CACO2.T39A','CACO2.T39B','CACO2.T39C']),
 'C_HEK293A_SARS_MOI2_vs_T0': (['HEK293A_T.T12A.MOI2','HEK293A_T.T12B.MOI2','HEK293A_T.T12C.MOI2'], ['HEK293A_T.T0'], ['HEK293A_T.T12A','HEK293A_T.T12B','HEK293A_T.T12C']),
}
for nm, (tr, ct, extra) in Csets.items():
    res, lfc, nl = run(DC, gD, ntcD, tr, ct)
    show(nm, res, 'T0 (pre-infection) ; NTC = EGFP-targeting guides (n=%d)' % ntcD.sum())
    res.to_csv(OUT+f'gene_{nm}.txt.gz', compression='gzip'); lfc.rename('lfc').to_csv(OUT+f'sgRNA_lfc_{nm}.txt.gz', compression='gzip')

# D. GSE197962 variants of concern ----------------------------------------------------------
E = pd.read_csv(RAW+'GSE197962_sgRNA_counts.txt.gz', sep='\t', index_col=0)
gE = E.Gene.values; ntcE = gE == 'NonTargetControl'; EC = E.drop(columns='Gene')
for tr, ct, nm in [(['WT'],['Uninfected_1','Uninfected_2','Input_1','Input_2'],'D_Vero?_WT_vs_Uninf+Input'),
                   (['Alpha_1','Alpha_2'],['Uninfected_1','Uninfected_2','Input_1','Input_2'],'D_Alpha_vs_Uninf+Input'),
                   (['Beta_1','Beta_2'],['Uninfected_1','Uninfected_2','Input_1','Input_2'],'D_Beta_vs_Uninf+Input')]:
    res, lfc, nl = run(EC, gE, ntcE, tr, ct)
    show(nm, res, 'Uninfected + Input; NTC = NonTargetControl')
    res.to_csv(OUT+f'gene_{nm}.txt.gz', compression='gzip')
pd.DataFrame(summ.values().__iter__().__next__()).head(0)
S = pd.concat(summ.values()); S.to_csv(OUT+'AAK1_reference_genes_all_screens.csv', index=False)

# E. GSE207981 gene-level counts (variants of concern; Mock vs infected, 6/9/12 h) ----------------
G = pd.read_csv(RAW+'GSE207981_raw_counts_table.txt.gz', sep='\t', index_col=0)
GC = G.drop(columns=['Ensembl_ID', 'Genome']).astype(float)
CPM = np.log2(GC / GC.sum() * 1e6 + 1)
rows = []
for h in ['6h', '9h', '12h']:
    for v in ['IT', 'US', 'UK']:
        cols = [c for c in GC if c.startswith(f'{h}_{v}_')]; mock = [c for c in GC if c.startswith(f'{h}_Mock_')]
        l = CPM[cols].mean(1) - CPM[mock].mean(1)
        z = (l - l.median()) / (1.4826 * (l - l.median()).abs().median())
        rows.append((f'{h}_{v}_vs_Mock', l.get('AAK1', np.nan), z.get('AAK1', np.nan), int((l > l.get('AAK1')).sum()), len(l), l.get('ACE2', np.nan), l.get('CTSL', np.nan), l.get('GAK', np.nan), l.get('RPL13A', np.nan)))
E = pd.DataFrame(rows, columns=['contrast', 'AAK1_log2FC', 'AAK1_robust_z', 'n_genes_higher', 'n_genes', 'ACE2', 'CTSL', 'GAK', 'RPL13A'])
print('\n### E_GSE207981 gene-level counts, infected vs Mock (positive = guides enriched = dependency)'); print(E.round(3).to_string())
E.to_csv(OUT+'E_GSE207981_gene_level_AAK1.csv', index=False)
