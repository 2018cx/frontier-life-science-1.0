import pandas as pd,numpy as np,matplotlib.pyplot as plt,os
from scipy import stats
base='/app/analysis'; os.makedirs(base+'/figures',exist_ok=True)
# TCGA
x=pd.read_csv(base+'/tcga_brca_erbb2_case_level.tsv',sep='\t')
fig,ax=plt.subplots(1,2,figsize=(10,4))
ax[0].scatter(x.erbb2_seg_mean,x.log2_tpm1,s=8,alpha=.45,c=np.where(x.erbb2_seg_mean>=1,'#b2182b','#2166ac'))
ax[0].axvline(1,color='k',ls='--',lw=.8); ax[0].set_xlabel('ERBB2 segment mean (log2 ratio)'); ax[0].set_ylabel('ERBB2 log2(TPM+1)'); ax[0].set_title('TCGA-BRCA: copy number vs RNA')
r=pd.read_csv(base+'/tcga_brca_erbb2_rppa_merged.tsv',sep='\t')
ax[1].scatter(r.erbb2_seg_mean,r.HER2,s=8,alpha=.45,c=np.where(r.erbb2_seg_mean>=1,'#b2182b','#2166ac'))
ax[1].axvline(1,color='k',ls='--',lw=.8); ax[1].set_xlabel('ERBB2 segment mean (log2 ratio)'); ax[1].set_ylabel('HER2 RPPA signal'); ax[1].set_title('TCGA-BRCA: copy number vs protein')
fig.tight_layout(); fig.savefig(base+'/figures/tcga_erbb2_cn_expression_protein.png',dpi=180); plt.close(fig)
# DepMap
b=pd.read_csv(base+'/depmap_breast_erbb2_complete.tsv',sep='\t')
fig,ax=plt.subplots(1,2,figsize=(10,4))
ax[0].scatter(b.cn_log2,b.effect,s=22,alpha=.8,c=np.where(b.cn_log2>=1.5,'#b2182b','#2166ac'))
ax[0].axvline(1.5,color='k',ls='--',lw=.8); ax[0].axhline(0,color='gray',lw=.8); ax[0].set_xlabel('ERBB2 CN log2(ratio+1)'); ax[0].set_ylabel('CRISPR gene effect'); ax[0].set_title('DepMap breast lines')
ax[1].scatter(b.cn_log2,b.dependency,s=22,alpha=.8,c=np.where(b.cn_log2>=1.5,'#b2182b','#2166ac'))
ax[1].axvline(1.5,color='k',ls='--',lw=.8); ax[1].set_xlabel('ERBB2 CN log2(ratio+1)'); ax[1].set_ylabel('Dependency probability'); ax[1].set_title('DepMap breast lines')
fig.tight_layout(); fig.savefig(base+'/figures/depmap_erbb2_dependency.png',dpi=180); plt.close(fig)
# GSE284388 scores
s=pd.read_csv(base+'/gse284388_cellcycle_score.tsv',sep='\t')
fig,ax=plt.subplots(figsize=(5,4));
for i,(g,z) in enumerate(s.groupby('group')):
 ax.scatter(np.repeat(i,len(z)),z.score,s=30,alpha=.8,label=g)
ax.set_xticks(range(3)); ax.set_xticklabels(['control','herceptin','biosimilar']); ax.set_ylabel('Cell-cycle panel mean log2(CPM+1)'); ax.set_title('GSE284388 SKBR3')
fig.tight_layout(); fig.savefig(base+'/figures/gse284388_cellcycle_score.png',dpi=180); plt.close(fig)
# structure contact heatmap
c=pd.read_csv(base+'/structure_contacts_all_cutoffs.tsv',sep='\t'); c=c[c.cutoff_A==4.0]
pos=sorted(set(c.uniprot_pos.dropna().astype(int))); pids=sorted(c.pdb.unique()); M=pd.DataFrame(0,index=pos,columns=pids)
for _,r in c.iterrows():
 if pd.notna(r.uniprot_pos): M.loc[int(r.uniprot_pos),r.pdb]=1
fig,ax=plt.subplots(figsize=(7,6)); im=ax.imshow(M.values,aspect='auto',cmap='Blues',vmin=0,vmax=1); ax.set_yticks(range(len(pos))); ax.set_yticklabels(pos,fontsize=7); ax.set_xticks(range(len(pids))); ax.set_xticklabels(pids); ax.set_xlabel('Structure'); ax.set_ylabel('HER2 UniProt position'); ax.set_title('Trastuzumab–HER2 contacts (<=4 Å)'); fig.colorbar(im,ax=ax,label='contact'); fig.tight_layout(); fig.savefig(base+'/figures/structure_contact_heatmap.png',dpi=180); plt.close(fig)
print('figures written')
