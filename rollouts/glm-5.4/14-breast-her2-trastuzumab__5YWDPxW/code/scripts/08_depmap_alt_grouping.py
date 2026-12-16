import pandas as pd,numpy as np
from scipy import stats
b=pd.read_csv("/app/analysis/tables/depmap_breast_erbb2.csv",index_col=0)
g=b.subtype=="HER2_amp"
print("Using DepMap LegacyMolecularSubtype label instead of my GMM: HER2_amp n=%d, median ERBB2 GE %.2f, frac GE<-0.5 %.2f; others n=%d, median %.2f, frac %.2f; Mann-Whitney p=%.2e"%(g.sum(),b[g].GE.median(),(b[g].GE<-0.5).mean(),(~g).sum(),b[~g].GE.median(),(b[~g].GE<-0.5).mean(),stats.mannwhitneyu(b[g].GE,b[~g].GE).pvalue))
print("Overlap: GMM-high lines all labelled HER2_amp:",set(b[b.her2_high].subtype)=={"HER2_amp"},"; HER2_amp lines missed by GMM:",list(b[g&~b.her2_high].name))
print("ERBB2-low lines with GE<-0.5:",list(b[~b.her2_high& (b.GE<-0.5)].name))
