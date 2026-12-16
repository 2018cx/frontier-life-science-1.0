"""Competitive gene-set tests on gene-level LATE/pTDP statistics (rank-based, no sample score)."""
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
TAB='/app/analysis/tables';d=pd.read_csv(TAB+'/seaad_gene_de.csv.gz')
def read_gmt(path):
 out={}
 for line in open(path):
  z=line.rstrip('\n').split('\t')
  if len(z)>2:out[z[0]]=set(z[2:])
 return out
hall=read_gmt('/app/data/raw/msigdb/h.all.v2026.1.Hs.symbols.gmt');gobp=read_gmt('/app/data/raw/msigdb/c5.go.bp.v2026.1.Hs.symbols.gmt')
sets={'IFN_alpha_hallmark':hall['HALLMARK_INTERFERON_ALPHA_RESPONSE'],'typeI_IFN_response_GOBP':gobp['GOBP_RESPONSE_TO_TYPE_I_INTERFERON'],'typeI_IFN_signaling_GOBP':gobp['GOBP_TYPE_I_INTERFERON_MEDIATED_SIGNALING_PATHWAY'],'JAK_STAT_signaling_GOBP':gobp['GOBP_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY_VIA_JAK_STAT'],'TYK2_ISG_panel':set(['TYK2','JAK1','IFNAR1','IFNAR2','STAT1','STAT2','IRF7','IRF9','ISG15','MX1','IFIT1','IFIT2','IFIT3','IFI44','IFI44L','OAS1','OAS2','OAS3','RSAD2','CXCL10','DDX58','IFIH1','USP18','B2M','TAP1','PSMB8','PSMB9'])}
rows=[]
for (region,model,term),z in d.groupby(['region','model','term']):
 z=z.dropna(subset=['t','p']).copy()
 for n,gs in sets.items():
  a=z[z.gene.isin(gs)].t.to_numpy();b=z[~z.gene.isin(gs)].t.to_numpy()
  if len(a)<3:continue
  u,p=mannwhitneyu(a,b,alternative='two-sided');rows.append({'region':region,'model':model,'term':term,'set':n,'n_set':len(a),'n_background':len(b),'mean_t_set':a.mean(),'mean_t_background':b.mean(),'median_t_set':np.median(a),'median_t_background':np.median(b),'mannwhitney_p':p})
r=pd.DataFrame(rows);r['fdr']=multipletests(r.mannwhitney_p,method='fdr_bh')[1];r.to_csv(TAB+'/seaad_geneset_enrichment.csv',index=False);print(r.to_string(index=False))
