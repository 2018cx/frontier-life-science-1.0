import pandas as pd,numpy as np
pl=pd.read_csv('/app/analysis/tables/clinvar_ttr_PLP_criteria.tsv',sep='\t').drop_duplicates('protein_change_full')
for ds in ['gnomad_r4','gnomad_r3','gnomad_r2_1']:
 g=pd.read_csv(f'/app/analysis/tables/gnomad_ttr_{ds}_protein_variants.tsv',sep='\t')
 g=g[(g.consequence=='missense_variant')&g.protein_change.notna()&(g.mature_pos>=1)&(g.mature_pos<=127)].copy(); g['af_max']=g[['exome_af','genome_af']].max(axis=1)
 g=g.sort_values('af_max',ascending=False).drop_duplicates('protein_change')
 overlap=set(pl.protein_change_full)&set(g.protein_change)
 print(ds,'unique missense',len(g),'P/LP overlap',len(overlap),'P/LP absent',len(pl)-len(overlap),'overlap AF>1e-4',sum(g[g.protein_change.isin(overlap)].af_max>1e-4),'AF>1e-3',sum(g[g.protein_change.isin(overlap)].af_max>1e-3))
 print(g[g.protein_change.isin(overlap)][['protein_change','af_max','exome_af','genome_af']].sort_values('af_max',ascending=False).head(10).to_string(index=False))
