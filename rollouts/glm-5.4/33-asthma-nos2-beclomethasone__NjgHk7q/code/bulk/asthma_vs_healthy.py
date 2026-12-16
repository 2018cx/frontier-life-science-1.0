"""Link 1 (disease-target): NOS2 in asthmatic vs healthy airway transcriptomes, re-analysed from GEO series matrices.
Per study: probes collapsed to genes (max-mean probe), Cohen's d (asthma - healthy) with Welch p, BH-FDR across genes,
percentile of NOS2's effect among all genes, and expression level (percentile of mean intensity).
Random-effects meta-analysis (DerSimonian-Laird) across studies + leave-one-out."""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, '/app/analysis')
import bulklib as B
from scipy import stats
STUDIES = {
 'GSE63142': dict(tissue='bronchial epithelial brushings (fresh)', group_col='individual: control', asthma=r'severe|not severe', healthy=r'^individual: control$'),
 'GSE43696': dict(tissue='bronchial epithelial brushings (fresh)', group_col='disease state: Control', asthma=r'severe|moderate', healthy=r'^disease state: Control$'),
 'GSE67472': dict(tissue='airway (3rd-4th generation) epithelium', group_col='disease state: asthma', asthma=r'asthma', healthy=r'healthy'),
 'GSE147878': dict(tissue='endobronchial biopsy', group_col='disease status: mild/moderate asthma', asthma=r'asthma', healthy=r'healthy'),
 'GSE44037': dict(tissue='cultured bronchial epithelial cells', group_col='condition: healthy', asthma=r'asthma', healthy=r'healthy', subset_col='tissue: bronchial epithelium', subset_val='bronchial'),
}
def char(ann, col):
    return ann[col].astype(str).str.replace(r'^[^:]*:\s*', '', regex=True).str.strip()
def run():
    rows = []; per_gene = {}
    for gse, cfg in STUDIES.items():
        df, ann, meta, gpl = B.gene_matrix(gse)
        if cfg.get('subset_col'):
            keep = char(ann, cfg['subset_col']).str.contains(cfg['subset_val'], case=False)
            df = df.loc[:, keep.values]; ann = ann[keep.values]
        g = char(ann, cfg['group_col'])
        is_a = g.str.contains(cfg['asthma'], case=False, regex=True); is_h = g.str.contains(cfg['healthy'], case=False, regex=True)
        is_a &= ~is_h
        assert not (is_a & is_h).any()
        n_a, n_h = int(is_a.sum()), int(is_h.sum())
        print(f'== {gse} {cfg["tissue"]}: asthma n={n_a}, healthy n={n_h}, genes={df.shape[0]}', flush=True)
        res = B.diff_table(df, is_a.values, is_h.values)
        res['gse'] = gse; per_gene[gse] = res
        mean_rank = df.mean(axis=1).rank(pct=True)
        for gene in ['NOS2', 'NOS1', 'NOS3', 'CLCA1', 'POSTN', 'SERPINA3']:
            r = res.loc[gene]
            rows.append(dict(gse=gse, gene=gene, d=r.d, p=r.p, padj=r.padj, n_asthma=n_a, n_healthy=n_h,
                             mean_asthma=df.loc[gene, is_a.values].mean(), mean_healthy=df.loc[gene, is_h.values].mean(),
                             det_asthma_frac=(df.loc[gene, is_a.values] > np.nanpercentile(df.values, 25)).mean(),
                             expression_percentile_overall=mean_rank[gene],
                             effect_percentile=(res.d < r.d).mean()))
    R = pd.DataFrame(rows); R.to_csv('/app/analysis/tables/asthma_vs_healthy_genes.csv', index=False)
    # gene-set summaries per study
    gs_rows = []
    for gse, res in per_gene.items():
        for setname, genes in B.GENES.items():
            g = [x for x in genes if x in res.index]
            gs_rows.append(dict(gse=gse, geneset=setname, n_genes=len(g), mean_d=res.loc[g, 'd'].mean(), median_d=res.loc[g, 'd'].median(),
                                frac_up=(res.loc[g, 'd'] > 0).mean(), mean_padj_nanmin=np.nanmin(res.loc[g, 'padj'])))
    G = pd.DataFrame(gs_rows); G.to_csv('/app/analysis/tables/asthma_vs_healthy_genesets.csv', index=False)
    n = R[R.gene == 'NOS2'].copy()
    n['se'] = np.sqrt((1 - n.d ** 2 / (4 * (n.n_asthma + n.n_healthy))) * (1 / n.n_asthma + 1 / n.n_healthy) + n.d ** 2 / (2 * (n.n_asthma + n.n_healthy)))
    meta = B.random_effects(n.d, n.se)
    loo = []
    for i in range(len(n)):
        m = n.drop(n.index[i]); re_ = B.random_effects(m.d, m.se); loo.append(dict(dropped=m.gse.iloc[i] if False else n.gse.iloc[i], mu=re_['mu'], p=re_['p']))
    out = dict(meta=meta, loo=loo)
    # meta-analysis of the control gene sets for context
    for setname in ['T2_positive_controls', 'IFN_type1_II_signature', 'housekeeping', 'other_NOS_isoforms']:
        ds, ses = [], []
        for gse, res in per_gene.items():
            genes = [x for x in B.GENES[setname] if x in res.index]
            r = n[n.gse == gse].iloc[0]; ds.append(res.loc[genes, 'd'].mean()); ses.append(r.se)
        out['meta_' + setname] = B.random_effects(ds, ses)
    json.dump(out, open('/app/analysis/tables/asthma_vs_healthy_meta.json', 'w'), indent=1)
    print(n[['gse', 'd', 'p', 'padj', 'n_asthma', 'n_healthy', 'mean_asthma', 'mean_healthy', 'expression_percentile_overall', 'effect_percentile']].round(4).to_string())
    print('NOS2 random-effects meta:', {k: round(v, 4) if isinstance(v, float) else v for k, v in meta.items()})
    for k in ['meta_T2_positive_controls', 'meta_IFN_type1_II_signature', 'meta_housekeeping', 'meta_other_NOS_isoforms']:
        print(k, {kk: round(vv, 3) for kk, vv in out[k].items() if isinstance(vv, float)})
    print(G[G.geneset.isin(['T2_positive_controls', 'IFN_type1_II_signature', 'other_NOS_isoforms'])].round(3).to_string())
if __name__ == '__main__':
    run()
