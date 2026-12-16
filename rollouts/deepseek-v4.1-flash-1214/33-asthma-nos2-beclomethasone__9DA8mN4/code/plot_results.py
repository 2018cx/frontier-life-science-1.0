import json,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
fig,axes=plt.subplots(1,3,figsize=(15,4))
# Fig 1 disease epithelial comparison
labels=['Healthy','Mild/mod','Severe'];means=[9.53,10.60,10.68];errs=[1.28,1.28,1.48]
axes[0].bar(labels,means,yerr=errs,capsize=3,color=['#8ED1FC','#FFB900','#F03A47']);axes[0].set_title('GSE63142 bronchial epithelium NOS2');axes[0].set_ylabel('log2 signal (mean ± SD)')
labels=['Healthy','Moderate','Severe'];means=[4.49,4.50,4.69];errs=[.24,.30,.35]
axes[1].bar(labels,means,yerr=errs,capsize=3,color=['#8ED1FC','#FFB900','#F03A47']);axes[1].set_title('GSE76262 induced sputum NOS2');axes[1].set_ylabel('log2 signal (mean ± SD)')
# treatment: GSE162120 pre vs post within groups
axes[2].bar(['FOR\npre','FOR\npost','SAL/FLU\npre','SAL/FLU\npost','FOR/BUD\npre','FOR/BUD\npost'],[3.386,3.988,4.490,3.470,3.287,2.777],color=['#888','#2A9D8F']*3);axes[2].set_title('GSE162120 ICS effects on NOS2');axes[2].set_ylabel('log2 CPM')
plt.tight_layout();plt.savefig('/app/analysis/results_summary.png',dpi=150)
