import sys,h5py,pandas as pd,numpy as np,io
sys.path.insert(0,'/app/analysis/scripts');from remote_hdf5 import HTTPRange
cols=pd.read_csv('/app/analysis/outputs/LINCS2020_cp_col_ids.tsv.gz',sep='\t');genes=pd.read_csv('/app/analysis/outputs/LINCS2020_gene_ids.tsv',sep='\t')
criz=pd.read_csv('/app/data/LINCS2020/crizotinib_instances.tsv',sep='\t');criz=criz[criz.qc_pass.astype(str).isin(['1','1.0','True'])];criz=criz[criz.cell_iname.isin(['BT20','HA1E','A375','A549'])&criz.pert_time.eq(24)]
# one fixed context for strongest assay QC: BT20 includes downstream replication phase I sh same cell
filtered_plates=set(criz.rna_plate)
all_meta=[]
for chunk in pd.read_csv('/app/data/LINCS2020/instinfo_beta.txt',sep='\t',chunksize=200000,low_memory=False):
 relevant=chunk.rna_plate.isin(filtered_plates)&chunk.pert_type.eq('trt_cp')&chunk.qc_pass.astype(str).isin(['1','1.0','True'])
 if relevant.any():all_meta.append(chunk[relevant])
cm=pd.concat(all_meta);print('plate profile count',cm.shape,flush=True)
selected=cols[cols.id.isin(set(cm.sample_id))].copy();meta=cm.set_index('sample_id').reindex(selected.id);meta.reset_index(drop=True,inplace=True);selected.reset_index(drop=True,inplace=True);assert selected.id.tolist()==cm.set_index('sample_id').reindex(selected.id).index.tolist()
orig_index=selected['index'].to_numpy();order=np.argsort(orig_index);orig_index=orig_index[order];selmeta=meta.iloc[order].copy()
gpath='/app/data/LINCS2020/geneinfo_beta.txt';gs=pd.read_csv(gpath,sep='\t');print(gs.feature_space.value_counts().to_string(),flush=True)
landmarks=set(gs.loc[gs.feature_space.eq('landmark'),'gene_id']);gi=genes.index[genes.id.astype(int).isin(landmarks)].to_numpy();gls=genes.index[genes.id.eq('2744')].to_numpy();gidx=np.array(sorted(set(gi)|set(gls)));print('landmark genes',len(gidx),'GLS index',gls,flush=True)
url='https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/level4/level4_beta_trt_cp_n1805898x12328.gctx';f=HTTPRange(url)
with h5py.File(io.BufferedReader(f),'r') as h:
 mat=h['/0/DATA/0/matrix'];print('layout',mat.shape,mat.chunks,mat.compression,flush=True)
 V=mat[:,gidx]
print('phase2 extracted',V.shape,'requests',f.nreq,'MB',f.bytes/1e6,flush=True)
Z=pd.DataFrame(V,columns=genes.loc[gidx,'id'],index=selected.id.iloc[order]);Z.to_pickle('/app/analysis/outputs/LINCS2020_crizplates_landmarks.pkl');selmeta.to_csv('/app/analysis/outputs/LINCS2020_selected_crizplates_metadata.tsv',sep='\t')
