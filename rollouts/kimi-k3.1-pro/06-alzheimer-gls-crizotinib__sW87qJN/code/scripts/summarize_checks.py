import pandas as pd,numpy as np,json
from scipy import stats
from statsmodels.stats.multitest import multipletests
out='/app/analysis/outputs/'
r=pd.read_csv(out+'GSE29652_final.tsv',sep='\t')
g=r[r.gene=='GLS'].copy();g['q_all8']=multipletests(g.adjusted_p,method='fdr_bh')[1]
print('Astrocyte GLS all measured probes\n',g[['probe','Braak1_log2mean','Braak2_log2mean','Braak3_log2mean','adjusted_beta','adjusted_p','q_all8','rho_gfap']].to_string(index=False))
print('Astrocyte reporter\n',r[(r.gene=='GFAP') & (r.probe=='203540_at')].to_string(index=False))
# One initial PF003 normalization extrapolates non-GLS plate differences into signature: use raw scale and exact logFC.
c=pd.read_csv('/app/data/GSE97460/GSE97460_PF003.cts.txt.gz',sep='\t',index_col=0)
m=pd.read_csv('/app/data/GSE97460/metadata.tsv',sep='\t');m=m[m.file.str.startswith('PF003_',na=False)].set_index('title').reindex(c.columns)
print('PF003 designs\n',m.groupby(['drug','concentration (um)']).size().to_string())
lfc=np.log2((c+0.5)/(c.sum()+0.5)*1e6)
for drug in ['Crizotinib','Albendazole (Albenza)','Aprepitant (MK - 0869)','Bortezomib (Velcade)','Gemcitabine HCl (Gemzar)','Idarubicin HCl','Mitoxantrone Hydrochloride']:
 z=m.drug.eq(drug);c0=m.drug.eq('DMSO')
 print(drug,'GLS_meanlog2FC',lfc.loc['GLS',z].mean()-lfc.loc['GLS',c0].mean(),'treatment_library_median',c.loc[:,z].sum().median(),'DMSO_library_median',c.loc[:,c0].sum().median())
print('Structural chemical matches')
comps=json.load(open(out+'GLS_ligand_chemical_comparison.json'))
print('n_compared',len(comps),'exact_key_matches',sum(x['inchikey']=='KTEIFNKAUNYNJU-GFCCVEGCSA-N' for x in comps),'max_similarity',max((x['tanimoto'],x['component']) for x in comps))
print('PDB directory files',len(__import__('glob').glob('/app/data/GLS_structures/*')))
