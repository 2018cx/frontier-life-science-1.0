# Stream LINCS L1000 Phase I Level 5 (GSE70138) dense matrix; pull crizotinib signatures, gene-OE controls, and
# compute cosine similarity of every signature to the crizotinib consensus (landmark genes).
import h5py, numpy as np, pandas as pd, json, sys
f=h5py.File('/app/data/raw/lincs/lincs_l5.gctx','r')
col=[x.decode() for x in f['0/META/COL/id'][:]]; row=[x.decode() for x in f['0/META/ROW/id'][:]]
sig=pd.read_csv('/app/data/raw/lincs/GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz',sep='\t').set_index('sig_id').loc[col]
gi=pd.read_csv('/app/data/raw/Homo_sapiens.gene_info.gz',sep='\t',usecols=['GeneID','Symbol']).drop_duplicates('GeneID').set_index('GeneID').Symbol
symbols=np.array([gi.get(int(r),r) for r in row]); 
gi_lm=pd.read_csv('/app/data/raw/lincs/GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz',sep='\t'); lm=set(gi_lm.loc[gi_lm.pr_is_lm==1,'pr_gene_id'].astype(str))
lm_idx=np.array([i for i,r in enumerate(row) if r in lm]); print('landmark genes:',len(lm_idx))
criz=np.where(sig.pert_iname.values=='crizotinib')[0]
oe_targets=['GLS','GLUL','GLS2','SLC1A2','SLC1A3','SLC38A1','SLC38A2','SLC7A11','GOT1','GOT2','GLUD1','MET','ALK','ROS1','TYRO3','AXL','MERTK','NTRK1','NTRK2','NTRK3','SRC','GSK3B','CDK4','CDK6','KRAS','AKT1','MTOR','MAPK1','MAPK3','STAT3','TP53','MYC','HIF1A']
oe=np.where(sig.pert_type.values=='trt_xpr')[0]
oe_sel=oe[[sig.pert_iname.values[i] in oe_targets for i in oe]]
print('crizotinib signatures:',len(criz),'OE signatures total:',len(oe),'OE selected:',len(oe_sel))
M=f['0/DATA/0/matrix']
def cols(idx):
    return M[np.sort(idx),:]
C=cols(criz); OE=cols(oe_sel)
np.save('/app/data/raw/lincs_criz_matrix.npy',C); np.save('/app/data/raw/lincs_oe_sel_matrix.npy',OE)
sig.iloc[criz].to_csv('/app/analysis/tables/lincs_crizotinib_sig_info.csv'); sig.iloc[oe_sel].to_csv('/app/analysis/tables/lincs_oe_sel_sig_info.csv')
np.save('/app/data/raw/lincs_symbols.npy',symbols)
# crizotinib consensus: mean over signatures from 10 uM, 24 h across cell lines (landmark genes), z-scored per signature
sigC=sig.iloc[criz].copy(); 
def z(v): v=v[:,lm_idx]; return (v-v.mean(1,keepdims=True))/(v.std(1,keepdims=True)+1e-9)
Cz=z(C)
sel=(sigC.pert_idose.values=='10.0 um')&(sigC.pert_itime.values=='24 h')
cons=Cz[sel].mean(0); cons/=np.linalg.norm(cons); print('consensus from',sel.sum(),'signatures')
# pass B: similarity of all signatures to consensus
sims=np.empty(len(col),dtype=np.float32)
for st in range(0,len(col),2000):
    blk=M[st:st+2000,:].astype(np.float32)[:,lm_idx]
    blk=(blk-blk.mean(1,keepdims=True))/(blk.std(1,keepdims=True)+1e-9)
    sims[st:st+blk.shape[0]]=blk@cons
out=sig[['pert_iname','pert_type','cell_id','pert_idose','pert_itime']].copy(); out['cos_criz_consensus']=sims
out.to_csv('/app/analysis/tables/lincs_all_sims_to_crizotinib.csv.gz')
print(out.groupby('pert_type').cos_criz_consensus.describe().round(3))
print(out.sort_values('cos_criz_consensus',ascending=False).head(25).to_string())
