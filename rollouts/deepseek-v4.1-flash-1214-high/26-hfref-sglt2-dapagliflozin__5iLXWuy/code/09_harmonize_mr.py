import pandas as pd, numpy as np, math
from pyliftover import LiftOver
# eQTL
import duckdb
q=duckdb.connect().execute("select * from read_parquet('/app/analysis/out/gtex_v10_kidney_SLC5A2_eqtl.parquet')").df().drop_duplicates('variant')
lift=LiftOver('/app/analysis/data/hg38ToHg19.over.chain.gz')
def lo(pos):
 x=lift.convert_coordinate('chr16',int(pos),'+')
 return int(x[0][1]) if x else None
q['hg19_pos']=[lo(x) for x in q.position];q=q[q.hg19_pos.notna()].copy();q['hg19_pos']=q.hg19_pos.astype(int)
# HF chr16 only
h=pd.read_csv('/app/analysis/data/GCST90654628.tsv',sep='\t',low_memory=False)
h=h[h.chromosome.astype(str)=='16'].copy()
# duplicate positions unlikely; merge direct then swapped
m=q.merge(h,left_on='hg19_pos',right_on='base_pair_location')
m=m[((m.alt==m.effect_allele)&(m.ref==m.other_allele))|((m.alt==m.other_allele)&(m.ref==m.effect_allele))].copy()
sw=(m.alt==m.other_allele)
m['eqtl_beta_hf_effect_allele']=np.where(sw,-m.beta_x,m.beta_x) # q beta per alt; if HF alt=ref, flip
m=m.drop_duplicates('variant')
m['eqtl_z']=m.beta_x/m.se;m['eqtl_F']=m.eqtl_z**2
# Wald: outcome beta per unit expression (in SD) = beta_out/beta_qtl (aligned alt as effect allele)
m['mr_beta_per_expr_sd']=m.beta_y/m.eqtl_beta_hf_effect_allele
m['mr_se_delta']=np.abs(m.standard_error/m.eqtl_beta_hf_effect_allele)
# first-order delta including outcome se and qtl se? outcome dominates; do bootstrap formula exact assuming independent normal ratio not simple. use Delta for g(a,b)=a/b: sqrt(se_y²/b² + a² se_b²/b^4)
m['mr_se_delta_exact']=np.sqrt((m.standard_error/m.eqtl_beta_hf_effect_allele)**2 + (m.beta_y**2*m.se**2/m.eqtl_beta_hf_effect_allele**4))
m['mr_z']=m.mr_beta_per_expr_sd/m.mr_se_delta_exact
m['mr_p']=2*__import__('scipy').stats.norm.sf(np.abs(m.mr_z))
# save reduced
cols=['variant','rsid','position','hg19_pos','ref','alt','beta_x','se','pvalue','median_tpm','effect_allele','other_allele','beta_y','standard_error','p_value','n','eqtl_z','eqtl_F','eqtl_beta_hf_effect_allele','mr_beta_per_expr_sd','mr_se_delta_exact','mr_z','mr_p']
out=m[cols].sort_values('pvalue');out.to_csv('/app/analysis/out/slc5a2_hfref_eqtl_matched.tsv',sep='\t',index=False)
print('matched',len(m),'unique HF positions',m.base_pair_location.nunique())
print('top eQTLs')
print(out.head(10)[['variant','rsid','hg19_pos','pvalue','eqtl_F','p_value','mr_beta_per_expr_sd','mr_z','mr_p']].to_string(index=False))
top=out.iloc[0]
print('\nTOP INSTRUMENT',top.to_dict())
print('n instruments p<5e-8',sum(out.pvalue<5e-8),'F>10',sum(out.eqtl_F>10))
print('HF locus minp',out.p_value.min(),'n',len(out),'bonf',min(1,out.p_value.min()*len(out)))
