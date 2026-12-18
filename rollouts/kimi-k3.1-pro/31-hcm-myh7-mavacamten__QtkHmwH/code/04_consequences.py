#!/usr/bin/env python3
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr

ROOT=Path(__file__).resolve().parents[1]
T=ROOT/'analysis'/'tables'
z=pd.read_csv(T/'clinvar_MYH7_gnomad_join.csv')
p=z[z.pathogenic_strong & z.hcm]
b=z[z.CLNSIG.isin(['Benign','Likely_benign','Benign/Likely_benign'])]
print('strong P/LP HCM n',len(p),'HCM-missense',p.MC.str.contains('missense_variant').sum(),'benign-missense',b.MC.str.contains('missense_variant').sum())
print('strong P/LP HCM LoF',p.MC.str.contains('frameshift_variant|nonsense|splice_donor_variant|splice_acceptor_variant').sum())
print('P/LP allele exact-match coverage',p.total_ac.notna().mean())
print('matched HCM P/LP AF quantiles',p.total_af.quantile([.5,.95,.99,1]).to_dict())
print('P/LP all seen under 1e-4', (p.total_af<1e-4).sum(), 'of',p.total_af.notna().sum())
print('benign seen AF>=1e-4', (b.total_af>=1e-4).sum(),'of',b.total_af.notna().sum())
print('strong HCM P/LP review states',p.CLNREVSTAT.value_counts().to_dict())
print('HCM VUS n',sum(z.hcm&z.CLNSIG.eq('Uncertain_significance')))
print('HCM conflicting n',sum(z.hcm&z.CLNSIG.eq('Conflicting_classifications_of_pathogenicity')))
print('unmatched P/LP variants',p.loc[p.total_ac.isna(),['variant_id_x','CLNVI','CLNHGVS']].head(10).to_string(index=False))
r663=p[p.hgvsp.eq('p.Arg663His')].iloc[0]
print('R663H',r663[['variant_id_x','CLNSIG','CLNREVSTAT','total_ac','total_an','total_af']].to_dict())
# Fisher comparisons are explicitly label-conditioned, not unbiased population prevalence estimates.
ap=int(p.MC.str.contains('missense_variant').sum());bp=len(p)-ap
ab=int(b.MC.str.contains('missense_variant').sum());bb=len(b)-ab
print('missense contingency',[[ap,bp],[ab,bb]],'Fisher',fisher_exact([[ap,bp],[ab,bb]]))

a=pd.read_csv(T/'GSE326720_KI_mavacamten_vs_control.csv').set_index('Unnamed: 0')
mut=pd.read_csv(T/'GSE326720_KI_vs_WT.csv').set_index('Unnamed: 0')
common=mut[mut.padj<.05].index.intersection(a.index)
j=mut.loc[common,['log2FoldChange','padj']].join(a.loc[common,['log2FoldChange','padj']],suffixes=('_KI','_MAV'))
print('mutant WT FDR genes with treatment results',len(j),'treatment-mutant effect correlation',j[['log2FoldChange_KI','log2FoldChange_MAV']].corr().iloc[0,1])
print('opposite signs',np.mean(np.sign(j.log2FoldChange_KI)!=np.sign(j.log2FoldChange_MAV)))
print('FDR treatment reversal',sum((j.padj_MAV<.05)&(np.sign(j.log2FoldChange_KI)!=np.sign(j.log2FoldChange_MAV))))
print('treatment significant all genes',sum(a.padj<.05))
print('specific treatment genes')
print(a[a.padj<.05][['gene_symbol','log2FoldChange','padj']].sort_values('padj').to_string())

normal=pd.read_csv(T/"GSE326721_age18_replication.csv",index_col=0)
print("24wk vs 18wk log2 difference correlation",normal.corr().iloc[0,1],"n",normal.dropna().shape[0])
print("treatment marker rows")
print(a[a.gene_symbol.isin(["Myh7","Myh6","Nppa","Nppb"])][["gene_symbol","log2FoldChange","padj"]].to_string())

print("independent 18wk correlation inputs")
c=pd.read_csv(T/"GSE326721_age18_replication.csv")
print(c.dropna().iloc[:,:2].corr().iloc[0,1])
print("raw assay-summary caution categories")
j=json.loads((ROOT/"data/raw/mavacamten_assaysummary.json").read_text());cols=j["Table"]["Columns"]["Column"]
rows=[dict(zip(cols,r["Cell"])) for r in j["Table"]["Row"]]
print("n rows",len(rows),"n unique AID",len(set(r["AID"] for r in rows)),"explicit human MYH9 GeneID4624",sum(r["Target GeneID"]=="4624" for r in rows))
print("Unrelated cell-screen outcomes",pd.Series([r["Activity Outcome"] for r in rows if r["AID"].startswith("13470")]).value_counts().to_dict())

import ast
common=pd.read_csv(T/"mavacamten_contact_positions.csv")
pocket=set(common[common.deposits.apply(lambda x:len(ast.literal_eval(x))==4)].position)
def coding_position(h):
 import re
 m=re.match(r"^p\.[A-Z][a-z]{2}(\d+)",str(h))
 return int(m.group(1)) if m else None
p=p.copy();p["coding_position"]=p.hgvsp.map(coding_position)
print("common pocket positions",sorted(pocket),"strong HCM P/LP exactly at them",sorted(set(p.coding_position)&pocket))
print("HCM P/LP coding positions available",p.coding_position.notna().sum(),"within residues1-780",p.coding_position.between(1,780).sum())
