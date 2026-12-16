import pandas as pd, numpy as np
from scipy.stats import fisher_exact
from pathlib import Path
O=Path('/app/analysis/tables')
# Human HBEC IL-4+IL-13 response, Ensembl IDs annotated to symbols
h=pd.read_csv(O/'GSE113185_HBEC_IL4_IL13_vs_NS_DESeq2.csv')
h=h[h.symbol.notna()].copy();h['key']=h.symbol.str.upper()
# Mouse IL-4Ra antibody response under HDM, Entrez IDs annotated to symbols
m=pd.read_csv(O/'GSE140900_mouse_lung_IL4RaAb_vs_control_hIgG_DESeq2.csv')
m=m[m.symbol.notna()].copy();m['key']=m.symbol.str.upper()
# collapse rare duplicate symbols by retaining the row with largest absolute LFC
h=h.assign(absLFC=h.log2FoldChange.abs()).sort_values('absLFC',ascending=False).drop_duplicates('key')
m=m.assign(absLFC=m.log2FoldChange.abs()).sort_values('absLFC',ascending=False).drop_duplicates('key')
z=h[['key','log2FoldChange','padj']].rename(columns={'log2FoldChange':'human_IL4IL13_log2FC','padj':'human_padj'}).merge(
  m[['key','log2FoldChange','padj']].rename(columns={'log2FoldChange':'mouse_IL4RaAb_log2FC','padj':'mouse_padj'}),on='key',how='inner').dropna()
human_ind=z[(z.human_padj<.05)&(z.human_IL4IL13_log2FC>1)]
human_rep=z[(z.human_padj<.05)&(z.human_IL4IL13_log2FC<-1)]
rows=[]
for label,x in [('human_IL4IL13_induced',human_ind),('human_IL4IL13_repressed',human_rep)]:
 expected_negative=label.endswith('induced')
 rows.append({'human_signature':label,'ortholog_genes':len(x),
  'mouse_IL4RaAb_log2FC_mean':x.mouse_IL4RaAb_log2FC.mean(),
  'mouse_IL4RaAb_negative_fraction':(x.mouse_IL4RaAb_log2FC<0).mean(),
  'mouse_IL4RaAb_positive_fraction':(x.mouse_IL4RaAb_log2FC>0).mean(),
  'mouse_IL4RaAb_significant_expected_direction':((x.mouse_IL4RaAb_log2FC<0)&(x.mouse_padj<.05)).sum() if expected_negative else ((x.mouse_IL4RaAb_log2FC>0)&(x.mouse_padj<.05)).sum(),
  'mouse_IL4RaAb_significant_opposite_direction':((x.mouse_IL4RaAb_log2FC>0)&(x.mouse_padj<.05)).sum() if expected_negative else ((x.mouse_IL4RaAb_log2FC<0)&(x.mouse_padj<.05)).sum()})
# Fisher tests against all shared expressed orthologs
bg=z.copy(); bg['human_induced']=(bg.human_padj<.05)&(bg.human_IL4IL13_log2FC>1); bg['mouse_repressed']=(bg.mouse_padj<.05)&(bg.mouse_IL4RaAb_log2FC<0)
tab=pd.crosstab(bg.human_induced,bg.mouse_repressed).reindex(index=[False,True],columns=[False,True],fill_value=0)
odds,p=fisher_exact(tab.values)
summary=pd.DataFrame(rows)
summary['background_ortholog_genes']=len(z)
summary['pearson_r_human_IL4IL13_vs_mouse_IL4RaAb_all_orthologs']=z.human_IL4IL13_log2FC.corr(z.mouse_IL4RaAb_log2FC)
summary['fisher_odds_human_induced_and_mouse_repressed']=odds
summary['fisher_p_human_induced_and_mouse_repressed']=p
summary.to_csv(O/'cross_species_IL4IL13_vs_IL4Ra_blockade.csv',index=False)
z.to_csv(O/'cross_species_IL4IL13_vs_IL4Ra_blockade_gene_level.csv',index=False)
print(summary.to_string(index=False));print(tab)
