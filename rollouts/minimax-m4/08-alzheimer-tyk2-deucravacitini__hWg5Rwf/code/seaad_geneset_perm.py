"""Gene-label permutation calibration for competitive pathway enrichment."""
import pandas as pd,numpy as np
from statsmodels.stats.multitest import multipletests
TAB='/app/analysis/tables';rng=np.random.default_rng(20261215)
def read_gmt(path):
 out={}
 for line in open(path):
  z=line.rstrip('\n').split('\t')
  if len(z)>2:out[z[0]]=set(z[2:])
 return out
hall=read_gmt('/app/data/raw/msigdb/h.all.v2026.1.Hs.symbols.gmt');gobp=read_gmt('/app/data/raw/msigdb/c5.go.bp.v2026.1.Hs.symbols.gmt')
sets={'IFN_alpha_hallmark':hall['HALLMARK_INTERFERON_ALPHA_RESPONSE'],'typeI_IFN_response_GOBP':gobp['GOBP_RESPONSE_TO_TYPE_I_INTERFERON'],'typeI_IFN_signaling_GOBP':gobp['GOBP_TYPE_I_INTERFERON_MEDIATED_SIGNALING_PATHWAY'],'JAK_STAT_signaling_GOBP':gobp['GOBP_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY_VIA_JAK_STAT'],'TYK2_ISG_panel':set(['TYK2','JAK1','IFNAR1','IFNAR2','STAT1','STAT2','IRF7','IRF9','ISG15','MX1','IFIT1','IFIT2','IFIT3','IFI44','IFI44L','OAS1','OAS2','OAS3','RSAD2','CXCL10','DDX58','IFIH1','USP18','B2M','TAP1','PSMB8','PSMB9'])}
rows=[]
for cell,path in [('neuron',TAB+'/seaad_gene_de.csv.gz'),('glia',TAB+'/glia/seaad_glia_gene_de.csv.gz')]:
 d=pd.read_csv(path)
 for (region,model,term),z in d.groupby(['region','model','term']):
  if model not in ['LATE_pos+ADNC+covariates','log1p(pTDP43_pct*1e4)+ADNC+covariates','AD_TDP+ vs AD_TDP- (ADNC High/Intermediate)']:continue
  z=z.dropna(subset=['t']).reset_index(drop=True);t=z.t.to_numpy();genes=z.gene.to_numpy();n=len(t)
  for sn,gs in sets.items():
   ii=np.array([i for i,g in enumerate(genes) if g in gs]);k=len(ii)
   if k<3:continue
   obs=t[ii].mean()-np.delete(t,ii).mean()
   # random gene sets, same size; two-sided
   perm=np.empty(10000)
   for j in range(10000):
    r=rng.choice(n,k,replace=False);mask=np.zeros(n,bool);mask[r]=True;perm[j]=t[mask].mean()-t[~mask].mean()
   p=(np.sum(np.abs(perm)>=abs(obs))+1)/(len(perm)+1)
   rows.append({'cell':cell,'region':region,'model':model,'term':term,'set':sn,'n_set':k,'observed_delta_mean_t':obs,'perm_p':p})
r=pd.DataFrame(rows);r['fdr']=multipletests(r.perm_p,method='fdr_bh')[1];r.to_csv(TAB+'/seaad_geneset_permutation.csv',index=False);print(r.to_string(index=False))
